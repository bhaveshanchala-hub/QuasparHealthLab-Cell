"""Select catalog cell models and contrast two lines for a local molecule.

Cell-line holdout is the catalog donor group already used to fit the frozen
models. The molecule is read from a local file and is not written into the
repository. Predicted differences use the frozen HTS002 fit. Interval
half-widths are fit on calibration rows only, one nominal dose at a time:
each development scaffold contributes its largest absolute paired-difference
error, and the 90% interval is the conformal order statistic of those values.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

import response_model


MODEL_NAMES = response_model.MODEL_NAMES
SLICE_NAMES = response_model.SLICE_NAMES
FROZEN_DIR = response_model.MODEL_CACHE / "frozen"
METRICS_PATH = response_model.MODEL_CACHE / "difference_metrics.json"


def select_models(rows, name=None, tissue=None, disease=None, paired_only=True):
    """Return catalog rows matching every supplied filter.

    A name query prefers an exact DepMap ID, cell-line name, or CCLE name.
    Otherwise it keeps names and CCLE names that start with the query.
    Tissue matches lineage or primary tissue. Disease matches the OncoTree
    disease. Matching ignores case.
    """
    chosen = list(rows)
    if paired_only:
        chosen = [row for row in chosen if row["paired_data_status"] == "paired"]
    if name:
        exact = [row for row in chosen if _name_exact(row, name)]
        chosen = exact if exact else [row for row in chosen if _name_prefix(row, name)]
    if tissue:
        needle = tissue.casefold()
        chosen = [
            row for row in chosen
            if needle in row["oncotree_lineage"].casefold()
            or needle in row["prism_primary_tissue"].casefold()
        ]
    if disease:
        needle = disease.casefold()
        chosen = [
            row for row in chosen
            if needle in row["oncotree_primary_disease"].casefold()
        ]
    return chosen


def _name_exact(row, query):
    needle = query.casefold()
    fields = (
        row["depmap_id_exact"],
        row["cell_line_name"],
        row["prism_ccle_name"],
        row["prism_matrix_row_id"],
    )
    return any(field and field.casefold() == needle for field in fields)


def _name_prefix(row, query):
    needle = query.casefold()
    return any(
        field and field.casefold().startswith(needle)
        for field in (row["cell_line_name"], row["prism_ccle_name"])
    )


def read_smiles(path):
    """Read one SMILES from a local file. Lines starting with # are notes."""
    if str(path) == "-":
        text = sys.stdin.read()
    else:
        text = Path(path).read_text(encoding="utf-8")
    lines = [
        line.strip() for line in text.splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    if len(lines) != 1:
        raise ValueError("The molecule file must contain one SMILES")
    return lines[0]


def calibration_row_index(cell_labels, scaffolds, cell_index, compound_index,
                          config, donor_groups=None):
    """Reproduce the calibration rows used to fit the frozen intervals."""
    if donor_groups is None:
        donor_groups = list(cell_labels)
    development_scaffolds, _test_scaffolds = response_model.holdout_ids(
        scaffolds, config.seed, config.test_fraction
    )
    development_groups, _test_groups = response_model.holdout_ids(
        donor_groups, config.seed + 1, config.test_fraction
    )
    development_cells = {
        label for label, group in zip(cell_labels, donor_groups)
        if group in development_groups
    }
    cell_seen = np.array([label in development_cells for label in cell_labels], dtype=bool)
    scaffold_seen = np.array(
        [label in development_scaffolds for label in scaffolds], dtype=bool
    )
    development_row = cell_seen[np.asarray(cell_index)] & scaffold_seen[np.asarray(compound_index)]
    development_positions = np.flatnonzero(development_row)
    generator = np.random.default_rng(config.seed + 2)
    n_calibration = max(1, int(round(development_positions.size * config.calibration_fraction)))
    n_calibration = min(n_calibration, development_positions.size - 1)
    draw = generator.permutation(development_positions.size)
    return np.sort(development_positions[draw[:n_calibration]])


def _cell_scores(frozen, cell_labels, expression_ids, expression):
    index = {label: position for position, label in enumerate(expression_ids)}
    missing = [label for label in cell_labels if label not in index]
    if missing:
        raise ValueError(f"Cell lines without expression: {missing[:3]}")
    rows = np.array([index[label] for label in cell_labels], dtype=np.int64)
    return frozen.preprocessor.transform(expression[rows])


def _novelty(frozen, cell_labels, fingerprints, scores):
    similarity = response_model.max_tanimoto(fingerprints, frozen.reference_fp)
    compound_novel = similarity < frozen.config.tanimoto_min
    distances = response_model.nearest_distances(
        scores, frozen.reference_coords, exclude_self=False
    )
    reference_index = {label: position for position, label in enumerate(frozen.reference_cells)}
    for position, label in enumerate(cell_labels):
        if label in reference_index:
            distances[position] = frozen.reference_neighbor[reference_index[label]]
    cell_novel = distances > frozen.cell_threshold
    return compound_novel, cell_novel


def predict_responses(frozen, frame, expression_ids, expression):
    """Predict every modeled row with the frozen models."""
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    doses = np.asarray(frame["doses"], dtype=np.float64)
    fingerprints = np.asarray(frame["fingerprints"], dtype=np.float64)
    scores = _cell_scores(frozen, frame["cell_labels"], expression_ids, expression)
    n_rows = int(doses.size)
    structure = np.empty(n_rows, dtype=np.float64)
    expression_pred = np.empty(n_rows, dtype=np.float64)
    chunk = frozen.config.chunk
    for start in range(0, n_rows, chunk):
        block = slice(start, min(start + chunk, n_rows))
        log_dose = np.log10(doses[block])[:, None]
        fingerprint = fingerprints[compound_index[block]]
        raw_structure = np.concatenate([fingerprint, log_dose], axis=1)
        raw_expression = np.concatenate(
            [fingerprint, log_dose, scores[cell_index[block]]], axis=1
        )
        structure[block] = frozen.structure.predict_raw(raw_structure)
        expression_pred[block] = frozen.expression.predict_raw(raw_expression)
        done = block.stop
        if done == n_rows or done % (chunk * 20) == 0:
            print(f"Predicted {done}/{n_rows} rows", file=sys.stderr)
    codes = response_model.dose_codes(doses)
    dose_pred, dose_abstain = frozen.dose.predict(codes)
    compound_novel, cell_novel = _novelty(
        frozen, frame["cell_labels"], fingerprints, scores
    )
    abstain = {
        "dose_median": dose_abstain,
        "structure": compound_novel[compound_index],
        "structure_expression": compound_novel[compound_index] | cell_novel[cell_index],
    }
    predicted = {
        "dose_median": dose_pred,
        "structure": structure,
        "structure_expression": expression_pred,
    }
    return predicted, abstain, codes, scores


def _pair_counts(residual, prediction, half_width):
    """Count unordered pairs. ``prediction`` is the predicted response, not the difference."""
    residual = np.asarray(residual, dtype=np.float64)
    prediction = np.asarray(prediction, dtype=np.float64)
    n_cells = int(residual.size)
    n_pairs = n_cells * (n_cells - 1) // 2
    if n_pairs == 0:
        return n_pairs, 0.0, 0, 0, 0, 0.0
    diff_r = np.abs(residual[:, None] - residual[None, :])
    diff_p = np.abs(prediction[:, None] - prediction[None, :])
    upper = np.triu_indices(n_cells, 1)
    abs_r = diff_r[upper]
    abs_p = diff_p[upper]
    resolved = abs_p > half_width
    covered = abs_r <= half_width
    return (
        n_pairs,
        float(abs_r.sum()),
        int(resolved.sum()),
        int(covered.sum()),
        int(np.count_nonzero(resolved & covered)),
        float(abs_p.sum()),
    )


def _empty_tally():
    return {
        "n_pairs": 0,
        "n_answered": 0,
        "sum_abs_answered": 0.0,
        "n_resolved": 0,
        "n_covered": 0,
        "n_resolved_covered": 0,
        "sum_abs_predicted": 0.0,
    }


def _add_tally(tally, residual, prediction, half_width):
    n_pairs, sum_abs, n_resolved, n_covered, n_both, sum_predicted = _pair_counts(
        residual, prediction, half_width
    )
    tally["n_pairs"] += n_pairs
    tally["n_answered"] += n_pairs
    tally["sum_abs_answered"] += sum_abs
    tally["n_resolved"] += n_resolved
    tally["n_covered"] += n_covered
    tally["n_resolved_covered"] += n_both
    tally["sum_abs_predicted"] += sum_predicted


def _finish_tally(answered, eligible):
    n_eligible = eligible["n_pairs"]
    n_answered = answered["n_answered"]

    def rate(numerator, denominator):
        if denominator == 0:
            return None
        return numerator / denominator

    return {
        "n_pairs": n_eligible,
        "n_answered": n_answered,
        "abstain_rate": rate(n_eligible - n_answered, n_eligible),
        "mae": rate(answered["sum_abs_answered"], n_answered),
        "mean_abs_predicted_difference": rate(answered["sum_abs_predicted"], n_answered),
        "resolution_rate": rate(answered["n_resolved"], n_answered),
        "coverage": rate(answered["n_covered"], n_answered),
        "coverage_among_resolved": rate(
            answered["n_resolved_covered"], answered["n_resolved"]
        ),
        "n_resolved": answered["n_resolved"],
    }


def _collapse_cells(cell_ids, response, predicted, abstain):
    """Average duplicate cell rows. A cell is answered only when every copy is."""
    order = np.argsort(cell_ids, kind="mergesort")
    cell_ids = cell_ids[order]
    response = response[order]
    predicted = predicted[order]
    abstain = abstain[order]
    breaks = np.flatnonzero(np.diff(cell_ids)) + 1
    starts = np.r_[0, breaks]
    ends = np.r_[breaks, cell_ids.size]
    kept_y = []
    kept_p = []
    for start, end in zip(starts, ends):
        if np.any(abstain[start:end]):
            continue
        if not np.all(np.isfinite(predicted[start:end])):
            continue
        kept_y.append(float(np.mean(response[start:end])))
        kept_p.append(float(np.mean(predicted[start:end])))
    return np.asarray(kept_y, dtype=np.float64), np.asarray(kept_p, dtype=np.float64)


def _mean_pair_abs(values):
    """Mean absolute difference over unordered pairs. ``values`` are per cell."""
    ordered = np.sort(np.asarray(values, dtype=np.float64))
    n_cells = int(ordered.size)
    if n_cells < 2:
        return None
    weights = (2 * np.arange(n_cells) - n_cells + 1).astype(np.float64)
    return float(np.dot(weights, ordered) / (n_cells * (n_cells - 1) / 2))


def _group_rows(compound_index, codes, mask):
    positions = np.flatnonzero(mask)
    if positions.size == 0:
        return []
    compound = compound_index[positions]
    dose = codes[positions]
    order = np.lexsort((positions, dose, compound))
    positions = positions[order]
    compound = compound[order]
    dose = dose[order]
    change = np.flatnonzero((np.diff(compound) != 0) | (np.diff(dose) != 0)) + 1
    starts = np.r_[0, change]
    ends = np.r_[change, positions.size]
    return [
        (int(compound[start]), int(dose[start]), positions[start:end])
        for start, end in zip(starts, ends)
    ]


def difference_half_widths(frozen, frame, predicted, codes, abstain):
    """Per-dose 90% half-widths from calibration scaffolds only."""
    calibration = calibration_row_index(
        frame["cell_labels"],
        frame["scaffolds"],
        frame["cell_index"],
        frame["compound_index"],
        frozen.config,
        frame.get("donor_groups"),
    )
    selected = np.zeros(codes.shape, dtype=bool)
    selected[calibration] = True
    selected &= (codes >= 0) & (codes < len(response_model.NOMINAL_DOSES))
    responses = np.asarray(frame["responses"], dtype=np.float64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    scaffolds = frame["scaffolds"]
    widths = {}
    for name in MODEL_NAMES:
        per_dose = []
        residual = responses - predicted[name]
        for dose in range(len(response_model.NOMINAL_DOSES)):
            gaps = {}
            mask = selected & (codes == dose)
            for compound, _dose, positions in _group_rows(compound_index, codes, mask):
                residual_values, prediction = _collapse_cells(
                    cell_index[positions],
                    residual[positions],
                    predicted[name][positions],
                    abstain[name][positions],
                )
                if prediction.size < 2:
                    continue
                compound_error = _mean_pair_abs(residual_values)
                scaffold = scaffolds[compound]
                gaps[scaffold] = max(gaps.get(scaffold, 0.0), compound_error)
            if not gaps:
                per_dose.append(None)
                continue
            per_dose.append(
                response_model.conformal_quantile(
                    np.asarray(list(gaps.values()), dtype=np.float64),
                    frozen.config.conformal_level,
                )
            )
        widths[name] = per_dose
    return widths


def _slice_cell_sets(frozen, frame):
    labels = frame["cell_labels"]
    groups = frame.get("donor_groups") or list(labels)
    group_of = dict(zip(labels, groups))
    development_groups = {group_of[label] for label in frozen.development_cells}
    development = {label for label in labels if group_of[label] in development_groups}
    held_out = {label for label in labels if group_of[label] not in development_groups}
    return {
        "unseen_scaffold": development,
        "unseen_cell": held_out,
        "unseen_both": held_out,
    }


def evaluate_differences(frozen, frame, expression_ids, expression, predicted=None,
                         abstain=None, codes=None, widths=None):
    """Score paired cell differences on the three held-out slices."""
    if predicted is None:
        predicted, abstain, codes, _scores = predict_responses(
            frozen, frame, expression_ids, expression
        )
    if widths is None:
        widths = difference_half_widths(frozen, frame, predicted, codes, abstain)
    responses = np.asarray(frame["responses"], dtype=np.float64)
    compound_index = np.asarray(frame["compound_index"], dtype=np.int64)
    cell_index = np.asarray(frame["cell_index"], dtype=np.int64)
    cell_labels = np.asarray(frame["cell_labels"], dtype=object)
    scaffolds = np.asarray(frame["scaffolds"], dtype=object)
    development_scaffolds = frozen.development_scaffolds
    cell_sets = _slice_cell_sets(frozen, frame)
    scaffold_is_development = np.array(
        [scaffold in development_scaffolds for scaffold in scaffolds], dtype=bool
    )
    nominal = (codes >= 0) & (codes < len(response_model.NOMINAL_DOSES))
    models = {}
    for name in MODEL_NAMES:
        models[name] = {}
        for slice_name in SLICE_NAMES:
            print(f"Scoring {name} / {slice_name}", file=sys.stderr)
            want_development_scaffold = slice_name == "unseen_cell"
            cell_ok = np.array(
                [label in cell_sets[slice_name] for label in cell_labels], dtype=bool
            )
            row_ok = nominal & cell_ok[cell_index]
            if want_development_scaffold:
                row_ok &= scaffold_is_development[compound_index]
            else:
                row_ok &= ~scaffold_is_development[compound_index]
            overall_answered = _empty_tally()
            overall_eligible = _empty_tally()
            by_dose = []
            for dose, half_width in enumerate(widths[name]):
                dose_answered = _empty_tally()
                dose_eligible = _empty_tally()
                mask = row_ok & (codes == dose)
                for _compound, _dose, positions in _group_rows(compound_index, codes, mask):
                    eligible_y, eligible_p = _collapse_cells(
                        cell_index[positions],
                        responses[positions],
                        predicted[name][positions],
                        np.zeros(positions.size, dtype=bool),
                    )
                    n_eligible = eligible_y.size * (eligible_y.size - 1) // 2
                    dose_eligible["n_pairs"] += n_eligible
                    if half_width is None or eligible_y.size < 2:
                        continue
                    answered_y, answered_p = _collapse_cells(
                        cell_index[positions],
                        responses[positions],
                        predicted[name][positions],
                        abstain[name][positions],
                    )
                    if answered_y.size >= 2:
                        _add_tally(
                            dose_answered, answered_y - answered_p, answered_p, half_width
                        )
                _add_tally_into(overall_answered, dose_answered)
                _add_tally_into(overall_eligible, dose_eligible)
                by_dose.append(_finish_tally(dose_answered, dose_eligible))
            models[name][slice_name] = {
                "overall": _finish_tally(overall_answered, overall_eligible),
                "by_dose": by_dose,
            }
    return {
        "checkpoint_id": response_model.CHECKPOINT_ID,
        "comparison": "response in cell A minus response in cell B",
        "half_width_by_dose": widths,
        "nominal_doses_uM": list(response_model.NOMINAL_DOSES),
        "models": models,
        "n_development_cells": len(cell_sets["unseen_scaffold"]),
        "n_held_out_cells": len(cell_sets["unseen_cell"]),
        "n_off_grid_rows": int(np.count_nonzero(codes < 0)),
    }


def _add_tally_into(total, part):
    for key, value in part.items():
        total[key] += value


def format_difference_report(metrics):
    lines = [
        "Predicted difference between two cell lines, HTS002 log2 fold change versus DMSO.",
        "Donor groups from the cell-model catalog are held out together.",
        "Half-widths use calibration scaffolds only. A compound's error is the mean",
        "absolute difference error across its development cell pairs. The scaffold",
        "contributes its largest compound error, and the interval is the 90% conformal",
        "order statistic. A contrast is resolved when the interval excludes zero.",
        (
            f"Development cell lines: {metrics['n_development_cells']}  "
            f"held-out cell lines: {metrics['n_held_out_cells']}"
        ),
        f"Off-grid dose rows left out of the paired comparison: {metrics['n_off_grid_rows']}",
        "",
    ]
    for slice_name in SLICE_NAMES:
        lines.append(slice_name)
        for name in MODEL_NAMES:
            block = metrics["models"][name][slice_name]["overall"]
            lines.append(f"  {name}: {_block_text(block)}")
        lines.append("  structure_expression by dose:")
        by_dose = metrics["models"]["structure_expression"][slice_name]["by_dose"]
        for dose, block in enumerate(by_dose):
            lines.append(
                f"    {metrics['nominal_doses_uM'][dose]:.8g} uM  {_block_text(block)}"
            )
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _block_text(block):
    return (
        f"pairs={block['n_pairs']}  answered={block['n_answered']}  "
        f"abstain={_num(block['abstain_rate'])}  MAE={_num(block['mae'])}  "
        f"predicted={_num(block['mean_abs_predicted_difference'])}  "
        f"resolved={_num(block['resolution_rate'])}  "
        f"coverage={_num(block['coverage'])}  "
        f"coverage_among_resolved={_num(block['coverage_among_resolved'])}"
    )


def _num(value):
    if value is None:
        return "na"
    return f"{value:.4f}"


def _require_one(rows, query, kind):
    if len(rows) == 1:
        return rows[0]
    if not rows:
        raise ValueError(f"No paired cell model matches {kind} {query!r}")
    names = ", ".join(
        f"{row['cell_line_name']} ({row['depmap_id_exact']})" for row in rows[:12]
    )
    raise ValueError(f"{kind} {query!r} matches {len(rows)} cell models: {names}")


def contrast_curves(frozen, catalog_rows, expression_ids, expression, cell_a, cell_b,
                    smiles, widths):
    """Predict the eight-dose difference for one local molecule and two cells."""
    parsed = response_model.structure_from_smiles(
        smiles, frozen.config.n_bits, frozen.config.radius
    )
    if parsed is None:
        raise ValueError("The SMILES is unparseable or contains more than one structure")
    first = _require_one(
        select_models(catalog_rows, name=cell_a), cell_a, "cell"
    )
    second = _require_one(
        select_models(catalog_rows, name=cell_b), cell_b, "cell"
    )
    if first["depmap_id_exact"] == second["depmap_id_exact"]:
        raise ValueError("The two cell models are the same")
    scores = _cell_scores(
        frozen,
        [first["depmap_id_exact"], second["depmap_id_exact"]],
        expression_ids,
        expression,
    )
    fingerprint = parsed["fingerprint"].reshape(1, -1)
    compound_novel, cell_novel = _novelty(
        frozen,
        [first["depmap_id_exact"], second["depmap_id_exact"]],
        fingerprint,
        scores,
    )
    doses = np.asarray(response_model.NOMINAL_DOSES, dtype=np.float64)
    log_dose = np.log10(doses)[:, None]
    tiled = np.repeat(fingerprint, doses.size, axis=0)
    structure = frozen.structure.predict_raw(np.concatenate([tiled, log_dose], axis=1))
    if not np.all(np.isfinite(structure)):
        raise ValueError("Structure prediction is not finite")
    curves = {}
    for offset, row in enumerate((first, second)):
        raw = np.concatenate(
            [tiled, log_dose, np.repeat(scores[offset:offset + 1], doses.size, axis=0)],
            axis=1,
        )
        curves[row["depmap_id_exact"]] = frozen.expression.predict_raw(raw)
    codes = response_model.dose_codes(doses)
    _dose_pred, dose_abstain = frozen.dose.predict(codes)
    development_groups = _development_groups(frozen, catalog_rows)
    series = []
    for dose, concentration in enumerate(doses):
        expression_diff = float(
            curves[first["depmap_id_exact"]][dose] - curves[second["depmap_id_exact"]][dose]
        )
        point = {
            "dose_median": 0.0,
            "structure": 0.0,
            "structure_expression": expression_diff,
        }
        abstain = {
            "dose_median": bool(dose_abstain[dose]),
            "structure": bool(compound_novel[0]),
            "structure_expression": bool(
                compound_novel[0] or cell_novel[0] or cell_novel[1]
            ),
        }
        # Structure and the dose median do not depend on the cell line.
        if not np.allclose(structure[dose], structure[dose]):
            raise ValueError("Structure prediction is not finite")
        dose_row = {"concentration_uM": float(concentration)}
        for name in MODEL_NAMES:
            half_width = widths[name][dose]
            difference = point[name]
            dose_row[name] = {
                "difference": difference,
                "half_width": half_width,
                "abstain": abstain[name] or half_width is None,
                "resolves": (
                    half_width is not None
                    and not abstain[name]
                    and abs(difference) > half_width
                ),
            }
        series.append(dose_row)
    return {
        "cell_a": _cell_public(first, development_groups),
        "cell_b": _cell_public(second, development_groups),
        "scaffold": parsed["scaffold"],
        "max_tanimoto_to_development": float(
            response_model.max_tanimoto(fingerprint, frozen.reference_fp)[0]
        ),
        "doses": series,
    }


def _development_groups(frozen, catalog_rows):
    group_of = {
        row["depmap_id_exact"]: row["same_donor_split_group"]
        for row in catalog_rows
        if row["paired_data_status"] == "paired"
    }
    return {
        group_of[label]
        for label in frozen.development_cells
        if label in group_of
    }


def _cell_public(row, development_groups):
    group = row["same_donor_split_group"]
    return {
        "depmap_id": row["depmap_id_exact"],
        "cell_line_name": row["cell_line_name"],
        "tissue": row["prism_primary_tissue"],
        "lineage": row["oncotree_lineage"],
        "disease": row["oncotree_primary_disease"],
        "donor_group": group,
        "donor_group_in_fit": group in development_groups,
    }


def format_contrast(result):
    lines = [
        "Local molecule. The SMILES file is not written into the repository.",
        f"Scaffold: {result['scaffold']}",
        f"Maximum Tanimoto similarity to a development compound: {result['max_tanimoto_to_development']:.4f}",
        "",
    ]
    for key in ("cell_a", "cell_b"):
        cell = result[key]
        status = "in the fit" if cell["donor_group_in_fit"] else "held out"
        lines.append(
            f"{key}: {cell['cell_line_name']} ({cell['depmap_id']}), "
            f"{cell['lineage']}, {cell['disease']}. "
            f"Donor group {cell['donor_group']} was {status}."
        )
    lines.append("")
    lines.append("Difference is cell A minus cell B, log2 fold change versus DMSO.")
    for dose in result["doses"]:
        parts = [f"{dose['concentration_uM']:.8g} uM"]
        for name in MODEL_NAMES:
            item = dose[name]
            if item["abstain"]:
                parts.append(f"{name}=abstain")
            else:
                decision = "excludes 0" if item["resolves"] else "includes 0"
                parts.append(
                    f"{name}={item['difference']:.4f} ± {item['half_width']:.4f} ({decision})"
                )
        lines.append("  " + "  ".join(parts))
    return "\n".join(lines) + "\n"


def format_model_list(rows):
    if not rows:
        return "No cell models matched.\n"
    lines = []
    for row in rows:
        lines.append(
            "\t".join((
                row["depmap_id_exact"],
                row["cell_line_name"],
                row["prism_ccle_name"],
                row["oncotree_lineage"],
                row["oncotree_primary_disease"],
                row["prism_primary_tissue"],
                row["same_donor_split_group"],
                row["paired_data_status"],
            ))
        )
    return "\n".join(lines) + "\n"


def _load_study():
    frozen, frame = response_model.load_frozen(FROZEN_DIR)
    expression_ids, _genes, expression = response_model.load_expression()
    catalog_rows = response_model.load_catalog()
    return frozen, frame, expression_ids, expression, catalog_rows


def _half_widths_from_metrics(payload):
    widths = payload["half_width_by_dose"]
    converted = {}
    for name in MODEL_NAMES:
        converted[name] = [
            None if value is None else float(value) for value in widths[name]
        ]
    return converted


def command_models(args):
    rows = select_models(
        response_model.load_catalog(),
        name=args.name,
        tissue=args.tissue,
        disease=args.disease,
        paired_only=not args.include_excluded,
    )
    sys.stdout.write(format_model_list(rows))
    return 0


def command_evaluate(_args):
    frozen, frame, expression_ids, expression, _catalog = _load_study()
    print("Scoring paired cell differences", file=sys.stderr)
    metrics = evaluate_differences(frozen, frame, expression_ids, expression)
    METRICS_PATH.parent.mkdir(parents=True, exist_ok=True)
    response_model.write_json(METRICS_PATH, metrics)
    sys.stdout.write(format_difference_report(metrics))
    return 0


def command_contrast(args):
    smiles = read_smiles(args.smiles_file)
    frozen, frame, expression_ids, expression, catalog_rows = _load_study()
    if METRICS_PATH.exists():
        widths = _half_widths_from_metrics(
            json.loads(METRICS_PATH.read_text(encoding="utf-8"))
        )
    else:
        predicted, _abstain, codes, _scores = predict_responses(
            frozen, frame, expression_ids, expression
        )
        widths = difference_half_widths(frozen, frame, predicted, codes, _abstain)
    result = contrast_curves(
        frozen, catalog_rows, expression_ids, expression,
        args.cell_a, args.cell_b, smiles, widths,
    )
    sys.stdout.write(format_contrast(result))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    models = commands.add_parser("models", help="list cell models")
    models.add_argument("--name", default=None)
    models.add_argument("--tissue", default=None)
    models.add_argument("--disease", default=None)
    models.add_argument("--include-excluded", action="store_true")
    models.set_defaults(func=command_models)
    evaluate = commands.add_parser("evaluate", help="score paired differences")
    evaluate.set_defaults(func=command_evaluate)
    contrast = commands.add_parser("contrast", help="predict one local molecule")
    contrast.add_argument("--cell-a", required=True)
    contrast.add_argument("--cell-b", required=True)
    contrast.add_argument("--smiles-file", required=True)
    contrast.set_defaults(func=command_contrast)
    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, OSError) as exc:
        print(str(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
