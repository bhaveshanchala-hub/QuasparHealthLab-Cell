#!/usr/bin/env python3
"""Portable, training-code-free predictor for the cell-pick model bundle.

This module imports ONLY the standard library and numpy. It never imports
``equation_benchmark``, ``response_model``, ``donor_signal_diagnostic`` or any
outcome table, so a fresh process can load a frozen bundle, read a coded
pretreatment profile and a list of compounds from files, and reproduce the
fitted model's predicted log2 fold change and its three strongest picks without
any fitting code or measured outcome in memory.

The bundle (written by ``cell_pick.build_bundle``) is one directory:

  manifest.json   format, provenance, units, source, and the SHA-256 of arrays.npz
  gene_ids.txt    the model's full stable gene vocabulary ("SYMBOL (ENTREZ)")
  compounds.json  one record per compound (broad id, chosen gene count, alpha,
                  and the code -> dose (uM) grid the compound was tested at)
  arrays.npz      flat float64 arrays for every compound's E2 expression model
                  and its drug-and-dose baseline (see ``load_bundle``)

The expression model for one compound is the reused FamilyFit E2:

  predicted = dose_median[code]
            + sum_j w_X[j]  * (x_std[j]            - col_mean_X[j])
            + sum_j w_Xz[j] * (x_std[j] * z        - col_mean_Xz[j])

where x_std is the chosen screened genes standardized by the training mean/sd
(absent or non-finite genes imputed with the training median, exactly as the
fit did), and z = (log10(dose_uM) - z_mu) / z_sd. The drug-and-dose baseline is
``dose_median[code]`` alone. Research use only; not a treatment recommendation.
"""
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np

BUNDLE_FORMAT = "qhl-cell-pick-model/1"
PICKS = 3
_GENE_HEADER = re.compile(r"^\s*(.*?)\s*\((\d+)\)\s*$")


# --- gene-id parsing/matching, copied verbatim from equation_benchmark so this
# --- module stands alone (a regression test asserts they agree on real ids).
def gene_identifier(header):
    """``(symbol, entrez)`` of a gene column: ``SYMBOL (ENTREZ)`` or a bare Entrez id."""
    text = str(header).strip()
    found = _GENE_HEADER.match(text)
    if found:
        return (found.group(1) or None), found.group(2)
    return (None, text) if text.isdigit() else (text or None, None)


def shared_entrez_ids(gene_headers):
    """Entrez ids carried by more than one column."""
    counts = {}
    for h in gene_headers:
        e = gene_identifier(h)[1]
        if e is not None:
            counts[e] = counts.get(e, 0) + 1
    return {k for k, n in counts.items() if n > 1}


class PortableEncoder:
    """Align a coded pretreatment profile to the model's gene order.

    Identical matching rule to ``cell_pick.CellEncoder``: an uploaded column
    matches a model gene by exact ``(symbol, entrez)`` pair, or by Entrez id when
    that id names exactly one model gene (so a renamed symbol still matches); an
    ambiguous Entrez id is treated as absent. Returns the aligned value vector
    and a boolean ``present`` mask so an absent gene (present=False, NaN) and a
    measured zero (present=True, 0.0) are never conflated.
    """

    def __init__(self, gene_ids, units, source, encoder_version):
        self.gene_ids = [str(g) for g in gene_ids]
        self.units = units
        self.source = source
        self.encoder_version = encoder_version
        self.n_genes = len(self.gene_ids)
        self._by_pair = {}
        self._by_entrez = {}
        for i, g in enumerate(self.gene_ids):
            symbol, entrez = gene_identifier(g)
            self._by_pair[(symbol, entrez)] = i
            if entrez is not None:
                self._by_entrez.setdefault(entrez, []).append(i)
        self._shared = shared_entrez_ids(self.gene_ids)

    def _match(self, symbol, entrez):
        pos = self._by_pair.get((symbol, entrez))
        if pos is None and entrez is not None and entrez not in self._shared \
                and len(self._by_entrez.get(entrez, ())) == 1:
            pos = self._by_entrez[entrez][0]
        return pos

    def encode(self, headers, row):
        values = np.full(self.n_genes, np.nan, dtype=np.float64)
        present = np.zeros(self.n_genes, dtype=bool)
        matched = 0
        for header, raw in zip(headers, row):
            symbol, entrez = gene_identifier(header)
            pos = self._match(symbol, entrez)
            if pos is None:
                continue
            matched += 1
            try:
                number = float(raw)
            except (TypeError, ValueError):
                continue
            if not math.isfinite(number):
                continue           # an explicit NaN upload stays "absent"
            values[pos] = number
            present[pos] = True
        n_present = int(present.sum())
        return {"values": values, "present": present, "n_genes": self.n_genes,
                "n_present": n_present, "n_absent": self.n_genes - n_present,
                "n_upload_columns": len(headers), "n_columns_matched_to_model": matched,
                "units": self.units, "source": self.source,
                "encoder_version": self.encoder_version}


def _sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_bundle(bundle_dir):
    """Load and integrity-check a bundle. Verifies the format and the arrays
    SHA-256 recorded in the manifest; raises ValueError on any mismatch."""
    bundle_dir = Path(bundle_dir)
    manifest = json.loads((bundle_dir / "manifest.json").read_text(encoding="utf-8"))
    if manifest.get("bundle_format") != BUNDLE_FORMAT:
        raise ValueError("Not a cell-pick model bundle")
    arrays_path = bundle_dir / "arrays.npz"
    if _sha256_file(arrays_path) != manifest["arrays_sha256"]:
        raise ValueError("arrays.npz differs from the SHA-256 recorded in the manifest")
    gene_ids = (bundle_dir / "gene_ids.txt").read_text(encoding="utf-8").splitlines()
    if hashlib.sha256("\n".join(gene_ids).encode("utf-8")).hexdigest() != manifest["gene_ids_sha256"]:
        raise ValueError("gene_ids.txt differs from the SHA-256 recorded in the manifest")
    compounds = json.loads((bundle_dir / "compounds.json").read_text(encoding="utf-8"))
    with np.load(arrays_path, allow_pickle=False) as z:
        arrays = {k: z[k] for k in z.files}
    encoder = PortableEncoder(gene_ids, manifest["units"], manifest["source"],
                              manifest["encoder_version"])
    offsets = np.concatenate([[0], np.cumsum(arrays["comp_k"].astype(np.int64))])
    by_broad = {}
    for i, rec in enumerate(compounds):
        lo, hi = int(offsets[i]), int(offsets[i + 1])
        by_broad[rec["broad_id"]] = {
            "index": i, "broad_id": rec["broad_id"], "position": rec["position"],
            "alpha": rec["alpha"], "n_genes": rec["n_genes_chosen"],
            "gene_cols": arrays["gene_cols"][lo:hi].astype(np.int64),
            "w_X": arrays["w_X"][lo:hi], "w_Xz": arrays["w_Xz"][lo:hi],
            "x_mu": arrays["x_mu"][lo:hi], "x_sd": arrays["x_sd"][lo:hi],
            "x_med": arrays["x_med"][lo:hi],
            "cm_X": arrays["cm_X"][lo:hi], "cm_Xz": arrays["cm_Xz"][lo:hi],
            "z_mu": float(arrays["z_mu"][i]), "z_sd": float(arrays["z_sd"][i]),
            "dose_median": arrays["dose_median"][i],
            "code_to_dose": arrays["code_to_dose"][i],
        }
    return {"manifest": manifest, "gene_ids": gene_ids, "encoder": encoder,
            "compounds": by_broad, "compound_order": [r["broad_id"] for r in compounds]}


def _predict_one(model, values, present, dose_code):
    """Expression and drug-and-dose predictions for one compound at one dose.

    ``values``/``present`` are the encoder's full-vocabulary vectors. Returns
    ``(expression, dose_median, supported)``; ``supported`` is False (and the
    predictions NaN) when the compound was not tested at ``dose_code``."""
    code = int(dose_code)
    dose_median = model["dose_median"]
    base = float(dose_median[code]) if 0 <= code < 8 else float("nan")
    dose_uM = float(model["code_to_dose"][code]) if 0 <= code < 8 else float("nan")
    if not (math.isfinite(base) and math.isfinite(dose_uM) and dose_uM > 0):
        return float("nan"), float("nan"), False
    cols = model["gene_cols"]
    # Personalization requires at least one of THIS compound's own model genes to
    # be present in the upload. With none present every gene would be imputed with
    # the training median, so a "personalized" prediction would be an artifact of
    # imputation, not of the cell. Fall back to the drug-and-dose baseline so a
    # profile that shares no genes with the model can never invent a personalized
    # pick (expression_pred == dose_median_pred for that compound).
    if not bool(present[cols].any()):
        return base, base, True
    x_raw = values[cols]
    x = np.where(np.isfinite(x_raw), x_raw, model["x_med"])   # absent/NaN -> training median
    x_std = (x - model["x_mu"]) / model["x_sd"]
    z = (math.log10(dose_uM) - model["z_mu"]) / model["z_sd"]
    contrib = float(model["w_X"] @ (x_std - model["cm_X"])
                    + model["w_Xz"] @ (x_std * z - model["cm_Xz"]))
    return base + contrib, base, True


SELECT_DECIMALS = 9  # quantization grid for ranking: sub-1e-9 gaps are true ties


def pick_indices(pred, picks=PICKS):
    """Indices of the ``picks`` strongest (lowest) predictions; NaN never picked.

    Predictions are quantized to ``SELECT_DECIMALS`` decimals before ranking so
    that two compounds predicted within 1e-9 of each other (a tie far below any
    measurable response) are ordered deterministically by panel position rather
    than by float-rounding noise. This makes the three picks identical across
    the training run, the exported bundle, and any other machine's arithmetic."""
    arr = np.asarray(pred, dtype=np.float64)
    arr = np.where(np.isfinite(arr), arr, np.inf)
    key = np.round(arr, SELECT_DECIMALS)
    return np.argsort(key, kind="mergesort")[:picks].tolist()


def predict_profile(bundle, headers, row, compounds, dose_code, picks=PICKS):
    """Predict for one uploaded profile across ``compounds`` at ``dose_code``.

    ``headers``/``row`` are the upload (gene-id columns and one row of values).
    ``compounds`` is a list of bundle compound ids (broad ids). Returns the
    per-compound expression and drug-and-dose predictions, each method's picks
    (the 3 strongest supported predictions), and the encoding summary. No
    measured outcome is read."""
    enc = bundle["encoder"].encode(headers, row)
    values, present = enc["values"], enc["present"]
    rows = []
    missing = []
    for cid in compounds:
        model = bundle["compounds"].get(cid)
        if model is None:
            missing.append(cid)
            rows.append({"compound": cid, "in_model": False, "supported": False,
                         "personalized": False, "n_model_genes": None,
                         "n_model_genes_present": 0,
                         "expression_pred": None, "dose_median_pred": None})
            continue
        n_present_model = int(present[model["gene_cols"]].sum())
        expr, dose_med, supported = _predict_one(model, values, present, dose_code)
        rows.append({"compound": cid, "in_model": True, "supported": bool(supported),
                     # personalized only if supported AND >=1 of this compound's own
                     # model genes is in the profile (else expression_pred == baseline)
                     "personalized": bool(supported and n_present_model > 0),
                     "n_model_genes": int(model["n_genes"]),
                     "n_model_genes_present": n_present_model,
                     "expression_pred": (float(expr) if math.isfinite(expr) else None),
                     "dose_median_pred": (float(dose_med) if math.isfinite(dose_med) else None)})

    def strongest(key):
        """The (up to ``picks``) strongest SUPPORTED compounds for one method.

        Only compounds with a finite prediction for this method are eligible; an
        unsupported compound (not in the model, or not tested at this dose) is
        NEVER substituted in to fill a short list. When fewer than ``picks``
        compounds are supported the shortlist abstains and is shorter than the
        budget. Ties below the 1e-9 grid break by panel position (stable sort)."""
        ok = [r for r in rows if r[key] is not None and math.isfinite(r[key])]
        ok.sort(key=lambda r: round(float(r[key]), SELECT_DECIMALS))
        return [r["compound"] for r in ok[:picks]]

    dose_picks = strongest("dose_median_pred")
    cell_picks = strongest("expression_pred")
    n_supported = sum(1 for r in rows if r["supported"])
    n_personalized = sum(1 for r in rows if r["personalized"])
    cell_picks_personalized = sum(
        1 for r in rows if r["compound"] in cell_picks and r["personalized"])

    notes = []
    if n_supported < picks:
        notes.append(
            f"only {n_supported} of {len(rows)} chosen compounds are supported at dose "
            f"code {int(dose_code)} (present in the model and tested at this dose); the "
            f"shortlist returns {n_supported} pick(s) and abstains from the remaining "
            f"{picks - n_supported} rather than fill them with unsupported compounds")
    if n_personalized == 0 and n_supported > 0:
        notes.append(
            "this profile shares no genes with any supported compound's model, so the "
            "cell-profile shortlist equals drug-and-dose: no personalized pick was made")
    elif 0 < n_personalized < n_supported:
        notes.append(
            f"{n_supported - n_personalized} supported compound(s) had none of their model "
            f"genes in this profile and fell back to drug-and-dose (not personalized)")

    return {
        "bundle_format": bundle["manifest"]["bundle_format"],
        "dose_code": int(dose_code),
        "encoding": {k: enc[k] for k in ("n_genes", "n_present", "n_absent",
                                         "n_upload_columns", "n_columns_matched_to_model",
                                         "units", "source", "encoder_version")},
        "per_compound": rows,
        "three_picks_from_drug_and_dose": dose_picks,
        "three_picks_using_this_cell_profile": cell_picks,
        "compounds_not_in_model": missing,
        "n_compounds_unsupported_at_dose": sum(1 for r in rows if r["in_model"] and not r["supported"]),
        "n_compounds_supported": n_supported,
        "n_compounds_personalized": n_personalized,
        "n_picks_returned": len(cell_picks),
        "abstained": bool(n_supported < picks),
        "cell_profile_personalized": bool(n_personalized > 0),
        "cell_picks_personalized_count": cell_picks_personalized,
        "notes": notes,
        "research_use_only": "cell-line drug-response model; not a treatment recommendation",
    }


def read_upload_csv(path):
    """Read a one-profile upload CSV: a header row of gene ids and one data row.
    Returns (headers, row). Blank cells become NaN (absent)."""
    import csv
    with open(path, newline="", encoding="utf-8") as handle:
        reader = list(csv.reader(handle))
    if len(reader) < 2:
        raise ValueError("upload CSV needs a gene-id header row and at least one value row")
    headers = [h.strip() for h in reader[0]]
    raw = reader[1]
    row = []
    for cell in raw:
        cell = cell.strip()
        row.append(float("nan") if cell == "" else cell)
    return headers, row


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description="cell-pick portable predictor (no training code)")
    parser.add_argument("--bundle", required=True, help="bundle directory")
    parser.add_argument("--profile", required=True, help="upload CSV: gene-id header + one value row")
    parser.add_argument("--compounds", required=True,
                        help="comma-separated compound (broad) ids, or a file with one per line")
    parser.add_argument("--dose-code", type=int, required=True)
    args = parser.parse_args(argv)
    bundle = load_bundle(args.bundle)
    comp_arg = args.compounds
    if Path(comp_arg).exists():
        compounds = [c.strip() for c in Path(comp_arg).read_text().splitlines() if c.strip()]
    else:
        compounds = [c.strip() for c in comp_arg.split(",") if c.strip()]
    headers, row = read_upload_csv(args.profile)
    out = predict_profile(bundle, headers, row, compounds, args.dose_code)
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
