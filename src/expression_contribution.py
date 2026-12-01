"""Does pretreatment expression add anything beyond drug and dose?

This experiment keeps the HTS002 donor and scaffold partitions from the
interaction-network pilot. It compares dose and compound-dose medians, a
neural model with no cell input, the full drug–cell–dose network, that same
network trained on a constant cell vector, and a factored network whose
cell-dependent term can be trained with within-compound contrasts.

The output remains the PRISM log2 fold change relative to DMSO. Exposure
duration is unknown. Nothing here is a patient-response model.

Settings below were fixed before this run's validation scores were read.
The exploratory frozen holdout is scored once, after selection and training.
"""

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import torch
from torch import nn

import interaction_network
import response_model


ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_ROOT = ROOT / ".data-cache" / "expression-ablation"
LOCKED_SPLIT = ROOT / ".data-cache" / "interaction" / "pilot" / "split_manifest.json"
EXPERIMENT_ID = "qhl-hts002-expression-contribution-0.1.0"
DEVELOPMENT_SLICES = ("val_scaffold", "val_donor", "val_both")
EXPLORATORY_SLICES = ("exploratory_scaffold", "exploratory_donor", "exploratory_both")
SLICE_ROLE = {
    "val_scaffold": "development_unseen_scaffold",
    "val_donor": "development_unseen_donor",
    "val_both": "development_unseen_scaffold_and_donor",
    "exploratory_scaffold": "exploratory_frozen_holdout_unseen_scaffold",
    "exploratory_donor": "exploratory_frozen_holdout_unseen_donor",
    "exploratory_both": "exploratory_frozen_holdout_unseen_scaffold_and_donor",
}


class ExperimentConfig:
    """Pre-specified comparison. Development scores do not edit these fields."""

    def __init__(self):
        self.pilot = interaction_network.TrainConfig()
        self.loss = "huber"
        self.seeds = tuple(self.pilot.seeds)
        self.inference_seed = int(self.pilot.seeds[0])
        self.contrast_weights = (0.0, 0.25, 1.0)
        self.contrast_pairs = 1024
        self.select_epochs = int(self.pilot.select_epochs)
        self.select_patience = 1
        self.bootstrap_draws = 400
        self.bootstrap_seed = 1904
        self.permutation_seed = 1904

    def as_dict(self):
        return {
            "experiment_id": EXPERIMENT_ID,
            "loss": self.loss,
            "loss_source": (
                "Huber was selected on development data in the HTS002 interaction "
                "pilot. This experiment does not search the loss again."
            ),
            "seeds": list(self.seeds),
            "inference_checkpoint": (
                f"full interaction network, seed {self.inference_seed}. "
                "This is the checkpoint the research inference CLI loads. "
                "It is not the ensemble and it is not chosen by comparing seeds."
            ),
            "contrast_weights": list(self.contrast_weights),
            "contrast_pairs_per_step": self.contrast_pairs,
            "contrast_sampling": (
                "Training rows only. Duplicate plates are averaged within a cell. "
                "Related lines that share a donor group contribute one cell, the "
                "lowest cell index, so they are not treated as independent donors. "
                "Each step draws compound-dose groups uniformly from groups with "
                "at least two donor groups, then two distinct donors. Pairs are "
                "not materialized. The dose input is the nominal concentration."
            ),
            "contrast_selection": (
                "Seed 1904 only, two epochs, patience 1, early stopping on the "
                "mean of the three development absolute MAEs. The retained epoch "
                "is then ranked by mean compound-macro cell-effect MAE. Ties use "
                "the lower absolute MAE and then the smaller contrast weight, so "
                "the zero-weight control wins a tie."
            ),
            "early_stopping": (
                "Every reported model, including the factored network, stops on "
                "the unweighted mean of the three development absolute MAEs. "
                "Those MAEs use finite labels and nominal dose codes. Cell-effect "
                "error is used only to choose the contrast weight."
            ),
            "bootstrap": (
                "400 resamples. Row MAE and RMSE differences use a two-way "
                "scaffold and donor multiplicity bootstrap. Cell-effect "
                "differences resample scaffolds of the precomputed per-compound "
                "errors. Draws in which a scaffold or donor is missed do not "
                "recompute within-compound demeaning."
            ),
            "permutation": (
                "Exploratory diagnostic on development slices. Expression profiles "
                "are deranged among cells that appear in the slice. A cell keeps "
                "one permuted profile for every drug and dose. Labels are unchanged."
            ),
            "absolute_prediction": (
                "Unseen compounds use the drug-and-dose component learned from "
                "training structures, or the training per-dose median. No "
                "held-out response is used as a compound reference."
            ),
            "expression_claim_rule": (
                "Pretreatment expression adds reproducible predictive value only "
                "if, on both development slices with unseen scaffolds, the full "
                "ensemble has lower MAE than the drug-plus-dose network and lower "
                "MAE than the constant-cell network, the resampled 97.5 percentile "
                "of each difference is negative, both seeds agree in sign, and "
                "permuting evaluation expression increases MAE. A gain only on "
                "seen scaffolds does not count. Cell-effect error is reported "
                "separately and is not a substitute for this absolute-error rule. "
                "The exploratory frozen holdout is not part of the rule."
            ),
            "pilot_settings": self.pilot.as_dict(),
            "patient_response_inference": False,
        }


class DrugDoseNet(nn.Module):
    """Structure and dose only. There is no cell-expression input."""

    def __init__(self, n_bits, drug_dim, dose_dim, inter_dim, hidden, dropout):
        super().__init__()
        self.drug = interaction_network._mlp(n_bits, hidden, drug_dim, dropout)
        self.dose = interaction_network._mlp(1, max(16, dose_dim), dose_dim, dropout)
        self.drug_proj = nn.Linear(drug_dim, inter_dim)
        self.dose_proj = nn.Linear(dose_dim, inter_dim)
        width = drug_dim + dose_dim + inter_dim
        self.head = nn.Sequential(
            nn.Linear(width, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, fingerprint, log_dose):
        drug = self.drug(fingerprint)
        dose = self.dose(log_dose)
        product = self.drug_proj(drug) * self.dose_proj(dose)
        return self.head(torch.cat((drug, dose, product), dim=-1)).squeeze(-1)


class FactoredResponseNet(nn.Module):
    """Absolute response is a drug-dose term plus a cell-dependent term.

    For one compound and dose, the drug-dose term is shared. A contrast
    between two cells therefore trains the cell-dependent term. Absolute
    predictions for an unseen compound still come from the drug-dose term,
    which is learned from training structures.
    """

    def __init__(self, n_bits, n_genes, drug_dim, cell_dim, dose_dim, inter_dim, hidden, dropout):
        super().__init__()
        self.drug = interaction_network._mlp(n_bits, hidden, drug_dim, dropout)
        self.cell = interaction_network._mlp(n_genes, hidden, cell_dim, dropout)
        self.dose = interaction_network._mlp(1, max(16, dose_dim), dose_dim, dropout)
        self.drug_proj = nn.Linear(drug_dim, inter_dim)
        self.cell_proj = nn.Linear(cell_dim, inter_dim)
        self.dose_proj = nn.Linear(dose_dim, inter_dim)
        self.base_head = nn.Sequential(
            nn.Linear(drug_dim + dose_dim + inter_dim, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )
        self.cell_head = nn.Sequential(
            nn.Linear(drug_dim + cell_dim + dose_dim + 3 * inter_dim, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def components(self, fingerprint, expression, log_dose):
        drug, drug_i, dose, dose_i = self._shared(fingerprint, log_dose)
        base = self.base_head(torch.cat((drug, dose, drug_i * dose_i), dim=-1)).squeeze(-1)
        cell_part = self._cell_part(drug, drug_i, dose, dose_i, expression)
        return base, cell_part

    def forward(self, fingerprint, expression, log_dose):
        base, cell_part = self.components(fingerprint, expression, log_dose)
        return base + cell_part

    def paired_difference(self, fingerprint, expression_i, expression_j, log_dose):
        """Cell-term difference with one shared drug and dose embedding."""
        drug, drug_i, dose, dose_i = self._shared(fingerprint, log_dose)
        left = self._cell_part(drug, drug_i, dose, dose_i, expression_i)
        right = self._cell_part(drug, drug_i, dose, dose_i, expression_j)
        return left - right

    def _shared(self, fingerprint, log_dose):
        drug = self.drug(fingerprint)
        dose = self.dose(log_dose)
        return drug, self.drug_proj(drug), dose, self.dose_proj(dose)

    def _cell_part(self, drug, drug_i, dose, dose_i, expression):
        cell = self.cell(expression)
        cell_i = self.cell_proj(cell)
        features = torch.cat((
            drug, cell, dose, drug_i * cell_i, drug_i * dose_i, cell_i * dose_i,
        ), dim=-1)
        return self.cell_head(features).squeeze(-1)


class ContrastIndex:
    """Sampled training contrasts. Held-out responses are never inserted."""

    def __init__(self, compound, dose_code, cell, donor, response, offsets, sizes, collapsed):
        self.compound = np.asarray(compound, dtype=np.int64)
        self.dose_code = np.asarray(dose_code, dtype=np.int64)
        self.cell = np.asarray(cell, dtype=np.int64)
        self.donor = np.asarray(donor)
        self.response = np.asarray(response, dtype=np.float32)
        self.offsets = np.asarray(offsets, dtype=np.int64)
        self.sizes = np.asarray(sizes, dtype=np.int64)
        self.related_lines_not_used_as_extra_evidence = int(collapsed)
        self.n_groups = int(self.sizes.size)
        self.n_observations = int(self.response.size)

    def sample(self, n_pairs, rng):
        if self.n_groups == 0:
            raise RuntimeError("Training data produced no two-donor contrasts")
        groups = rng.integers(0, self.n_groups, size=int(n_pairs))
        sizes = self.sizes[groups]
        first = rng.integers(0, sizes)
        second = (first + 1 + rng.integers(0, sizes - 1)) % sizes
        left = self.offsets[groups] + first
        right = self.offsets[groups] + second
        return {
            "compound": self.compound[left],
            "dose_code": self.dose_code[left],
            "cell_i": self.cell[left],
            "cell_j": self.cell[right],
            "response_i": self.response[left],
            "response_j": self.response[right],
            "donor_i": self.donor[left],
            "donor_j": self.donor[right],
        }


def build_contrast_index(responses, cell_index, compound_index, codes, donors, train_mask):
    """Average plates, keep one cell per donor, and drop groups with one donor."""
    responses = np.asarray(responses, dtype=np.float64)
    cell_index = np.asarray(cell_index, dtype=np.int64)
    compound_index = np.asarray(compound_index, dtype=np.int64)
    codes = np.asarray(codes)
    donors = np.asarray(donors)
    train_mask = np.asarray(train_mask, dtype=bool)
    chosen = np.flatnonzero(train_mask & (codes >= 0) & (codes < 8) & np.isfinite(responses))
    if chosen.size == 0:
        raise RuntimeError("No finite training rows are available for contrasts")
    compound = compound_index[chosen]
    dose = codes[chosen].astype(np.int64)
    cell = cell_index[chosen]
    order = np.lexsort((cell, dose, compound))
    compound = compound[order]
    dose = dose[order]
    cell = cell[order]
    values = responses[chosen][order]
    change = _changes(compound, dose, cell)
    starts = np.r_[0, change]
    counts = np.diff(np.r_[starts, values.size])
    mean = np.add.reduceat(values, starts) / counts
    compound = compound[starts]
    dose = dose[starts]
    cell = cell[starts]
    donor = donors[cell]
    order = np.lexsort((cell, donor, dose, compound))
    compound = compound[order]
    dose = dose[order]
    cell = cell[order]
    donor = donor[order]
    mean = mean[order]
    change = _changes(compound, dose, donor)
    starts = np.r_[0, change]
    collapsed = int(np.sum(np.diff(np.r_[starts, mean.size]) - 1))
    # The lowest cell index within a donor is deterministic and does not use the response.
    compound = compound[starts]
    dose = dose[starts]
    cell = cell[starts]
    donor = donor[starts]
    mean = mean[starts]
    order = np.lexsort((donor, dose, compound))
    compound = compound[order]
    dose = dose[order]
    cell = cell[order]
    donor = donor[order]
    mean = mean[order]
    change = _changes(compound, dose)
    starts = np.r_[0, change]
    counts = np.diff(np.r_[starts, mean.size])
    keep = counts >= 2
    group_compound = []
    group_dose = []
    flat_cell = []
    flat_donor = []
    flat_response = []
    offsets = []
    sizes = []
    cursor = 0
    for start, count, kept in zip(starts, counts, keep):
        if not kept:
            continue
        stop = start + count
        group_compound.append(np.full(count, compound[start], dtype=np.int64))
        group_dose.append(np.full(count, dose[start], dtype=np.int64))
        flat_cell.append(cell[start:stop])
        flat_donor.append(donor[start:stop])
        flat_response.append(mean[start:stop])
        offsets.append(cursor)
        sizes.append(count)
        cursor += count
    if not sizes:
        raise RuntimeError("No compound-dose group has two training donor groups")
    return ContrastIndex(
        np.concatenate(group_compound),
        np.concatenate(group_dose),
        np.concatenate(flat_cell),
        np.concatenate(flat_donor),
        np.concatenate(flat_response),
        offsets,
        sizes,
        collapsed,
    )


def _changes(*columns):
    changed = np.zeros(columns[0].shape[0] - 1, dtype=bool)
    for column in columns:
        changed |= column[1:] != column[:-1]
    return np.flatnonzero(changed) + 1


def build_drug_dose(config, seed):
    interaction_network._seed(seed)
    pilot = config.pilot
    return DrugDoseNet(
        pilot.n_bits, pilot.drug_dim, pilot.dose_dim, pilot.inter_dim, pilot.hidden, pilot.dropout
    )


def build_factored(config, n_genes, seed):
    interaction_network._seed(seed)
    pilot = config.pilot
    return FactoredResponseNet(
        pilot.n_bits, n_genes, pilot.drug_dim, pilot.cell_dim, pilot.dose_dim,
        pilot.inter_dim, pilot.hidden, pilot.dropout,
    )


def parameter_count(model):
    return int(sum(parameter.numel() for parameter in model.parameters()))


def fit_model(model, kind, fingerprint, expression, doses, responses, cell_index,
              compound_index, train_index, masks, config, seed, contrast_index,
              contrast_weight, max_epochs, patience):
    """Fit one model. Early stopping reads development absolute error only."""
    interaction_network._seed(seed)
    model.to("cpu")
    pilot = config.pilot
    criterion = interaction_network._loss(config.loss, pilot.huber_delta)
    optimizer = torch.optim.AdamW(
        model.parameters(), lr=pilot.learning_rate, weight_decay=pilot.weight_decay
    )
    generator = np.random.default_rng(seed)
    contrast_rng = np.random.default_rng(seed + 17)
    best_state = {key: value.detach().cpu().clone() for key, value in model.state_dict().items()}
    best_score = float("inf")
    waited = 0
    history = []
    y = np.asarray(responses, dtype=np.float32)
    nominal_log = np.asarray(response_model.NOMINAL_LOGS, dtype=np.float32)
    for epoch in range(int(max_epochs)):
        model.train()
        seen = 0
        total = 0.0
        for rows in interaction_network._batches(train_index, pilot.batch_size, generator, True):
            optimizer.zero_grad(set_to_none=True)
            prediction = _forward_rows(
                model, kind, fingerprint, expression, doses, cell_index, compound_index, rows
            )
            loss = criterion(prediction, torch.from_numpy(y[rows]))
            if contrast_weight > 0:
                if kind != "factored":
                    raise AssertionError("Contrast loss is only defined for the factored model")
                batch = contrast_index.sample(config.contrast_pairs, contrast_rng)
                difference = model.paired_difference(
                    torch.from_numpy(fingerprint[batch["compound"]]),
                    torch.from_numpy(expression[batch["cell_i"]]),
                    torch.from_numpy(expression[batch["cell_j"]]),
                    torch.from_numpy(nominal_log[batch["dose_code"]][:, None]),
                )
                target = torch.from_numpy(batch["response_i"] - batch["response_j"])
                loss = loss + float(contrast_weight) * criterion(difference, target)
            if not torch.isfinite(loss):
                raise RuntimeError("Training loss stopped being finite")
            loss.backward()
            for parameter in model.parameters():
                if parameter.grad is not None and not torch.isfinite(parameter.grad).all():
                    raise RuntimeError("Training gradient stopped being finite")
            nn.utils.clip_grad_norm_(model.parameters(), pilot.gradient_clip)
            optimizer.step()
            total += float(loss.detach()) * int(rows.size)
            seen += int(rows.size)
        score, slice_scores = _development_mae(
            model, kind, fingerprint, expression, doses, responses, cell_index,
            compound_index, masks, pilot.batch_size,
        )
        history.append({
            "epoch": epoch + 1,
            "train_loss": total / seen,
            "validation_mae": score,
            "slices": slice_scores,
        })
        print(
            f"{kind} seed {seed} weight {contrast_weight:g} epoch {epoch + 1} "
            f"train_loss {total / seen:.4f} validation_mae {score:.4f}",
            file=sys.stderr,
        )
        if score < best_score - 1e-5:
            best_score = score
            best_state = {key: value.detach().cpu().clone() for key, value in model.state_dict().items()}
            waited = 0
        else:
            waited += 1
            if waited >= int(patience):
                break
    model.load_state_dict(best_state)
    model.eval()
    return {
        "best_validation_mae": best_score,
        "history": history,
        "seed": int(seed),
        "contrast_weight": float(contrast_weight),
        "parameters": parameter_count(model),
    }


def _development_mae(model, kind, fingerprint, expression, doses, responses, cell_index,
                     compound_index, masks, batch_size):
    scores = {}
    for name in DEVELOPMENT_SLICES:
        indices = np.flatnonzero(masks[name])
        if indices.size == 0:
            raise AssertionError(f"Validation slice {name} is empty")
        predicted = predict_rows(
            model, kind, fingerprint, expression, doses, cell_index, compound_index,
            indices, batch_size,
        )
        row_codes = response_model.dose_codes(doses[indices])
        finite = (
            np.isfinite(responses[indices]) & np.isfinite(predicted)
            & (row_codes >= 0) & (row_codes < 8)
        )
        if not np.any(finite):
            raise AssertionError(f"Validation slice {name} has no eligible rows")
        scores[name] = float(np.mean(np.abs(predicted[finite] - responses[indices][finite])))
    return float(np.mean(list(scores.values()))), scores


def _forward_rows(model, kind, fingerprint, expression, doses, cell_index, compound_index, rows):
    drug = torch.from_numpy(fingerprint[compound_index[rows]])
    log_dose = torch.from_numpy(np.log10(doses[rows]).astype(np.float32)[:, None])
    if kind == "drug_dose":
        return model(drug, log_dose)
    cell = torch.from_numpy(expression[cell_index[rows]])
    return model(drug, cell, log_dose)


@torch.no_grad()
def predict_rows(model, kind, fingerprint, expression, doses, cell_index, compound_index,
                 indices, batch_size):
    model.eval()
    indices = np.asarray(indices, dtype=np.int64)
    predicted = np.empty(indices.size, dtype=np.float64)
    start = 0
    for rows in interaction_network._batches(indices, batch_size, None, False):
        prediction = _forward_rows(
            model, kind, fingerprint, expression, doses, cell_index, compound_index, rows
        )
        predicted[start:start + rows.size] = prediction.detach().cpu().numpy()
        start += rows.size
    return predicted


def shared_evaluation_mask(y, codes, predictions):
    """One row set for every model, including the cell-effect calculation."""
    y = np.asarray(y, dtype=np.float64)
    codes = np.asarray(codes)
    n = int(y.shape[0])
    nonfinite_label = ~np.isfinite(y)
    off_grid = ~nonfinite_label & ~((codes >= 0) & (codes < 8))
    nonfinite_prediction = np.zeros(n, dtype=bool)
    for predicted in predictions.values():
        if len(predicted) != n:
            raise AssertionError("Models were scored on different rows")
        nonfinite_prediction |= ~np.isfinite(predicted)
    nonfinite_prediction &= ~nonfinite_label & ~off_grid
    keep = ~nonfinite_label & ~off_grid & ~nonfinite_prediction
    if int(keep.sum() + nonfinite_label.sum() + off_grid.sum() + nonfinite_prediction.sum()) != n:
        raise AssertionError("Exclusion reasons do not partition the slice")
    if not np.any(keep):
        raise AssertionError("The shared evaluation set is empty")
    exclusions = {
        "n_slice": n,
        "n_evaluated": int(keep.sum()),
        "excluded_nonfinite_label": int(nonfinite_label.sum()),
        "excluded_off_grid_dose": int(off_grid.sum()),
        "excluded_nonfinite_prediction": int(nonfinite_prediction.sum()),
    }
    return keep, exclusions


def cell_effect_details(y, predicted, compound_index, cell_index, codes, mask):
    """Compound-macro cell-effect error, including one value per compound."""
    y = np.asarray(y, dtype=np.float64)
    predicted = np.asarray(predicted, dtype=np.float64)
    compound_index = np.asarray(compound_index, dtype=np.int64)
    cell_index = np.asarray(cell_index, dtype=np.int64)
    codes = np.asarray(codes, dtype=np.int64)
    mask = np.asarray(mask, dtype=bool)
    chosen = np.flatnonzero(mask & (codes >= 0) & (codes < 8))
    empty = {"n_compounds": 0, "cell_effect_mae": None, "macro_response_mae": None,
             "compound_ids": [], "cell_effect_per_compound": []}
    if chosen.size == 0:
        return empty
    compound = compound_index[chosen]
    dose = codes[chosen]
    cell = cell_index[chosen]
    order = np.lexsort((cell, dose, compound))
    compound = compound[order]
    dose = dose[order]
    cell = cell[order]
    observed = y[chosen][order]
    expected = predicted[chosen][order]
    change = _changes(compound, dose, cell)
    starts = np.r_[0, change]
    valid = np.logical_and.reduceat(np.isfinite(observed) & np.isfinite(expected), starts)
    if not np.any(valid):
        return empty
    counts = np.diff(np.r_[starts, observed.size])
    observed = np.add.reduceat(observed, starts) / counts
    expected = np.add.reduceat(expected, starts) / counts
    compound = compound[starts][valid]
    dose = dose[starts][valid]
    observed = observed[valid]
    expected = expected[valid]
    order = np.lexsort((dose, compound))
    compound = compound[order]
    dose = dose[order]
    observed = observed[order]
    expected = expected[order]
    change = _changes(compound, dose)
    starts = np.r_[0, change]
    counts = np.diff(np.r_[starts, observed.size])
    keep = counts >= 2
    if not np.any(keep):
        return empty
    observed_mean = np.repeat(np.add.reduceat(observed, starts) / counts, counts)
    expected_mean = np.repeat(np.add.reduceat(expected, starts) / counts, counts)
    effect = np.abs((observed - observed_mean) - (expected - expected_mean))
    response = np.abs(observed - expected)
    effect = np.add.reduceat(effect, starts) / counts
    response = np.add.reduceat(response, starts) / counts
    compound = compound[starts]
    effect = effect[keep]
    response = response[keep]
    compound = compound[keep]
    order = np.argsort(compound, kind="mergesort")
    compound = compound[order]
    effect = effect[order]
    response = response[order]
    change = np.flatnonzero(np.diff(compound) != 0) + 1 if compound.size else np.array([], dtype=np.int64)
    starts = np.r_[0, change]
    counts = np.diff(np.r_[starts, compound.size])
    return {
        "n_compounds": int(starts.size),
        "cell_effect_mae": float(np.mean(np.add.reduceat(effect, starts) / counts)),
        "macro_response_mae": float(np.mean(np.add.reduceat(response, starts) / counts)),
        "compound_ids": [int(item) for item in compound[starts]],
        "cell_effect_per_compound": [float(item) for item in np.add.reduceat(effect, starts) / counts],
    }


def training_reference_predictions(responses, compound_index, codes, train_mask):
    """Per-dose median and compound-dose median with a per-dose fallback.

    Both tables are estimated from training rows. A compound that is absent
    from training receives the training per-dose median. Held-out labels are
    not read.
    """
    responses = np.asarray(responses, dtype=np.float64)
    compound_index = np.asarray(compound_index, dtype=np.int64)
    codes = np.asarray(codes)
    train_mask = np.asarray(train_mask, dtype=bool)
    usable = (codes >= 0) & (codes < 8) & np.isfinite(responses)
    on = train_mask & usable
    n_compounds = int(compound_index.max()) + 1 if compound_index.size else 0
    table = np.full((n_compounds, 8), np.nan, dtype=np.float64)
    if np.any(on):
        key = compound_index[on] * 8 + codes[on].astype(np.int64)
        order = np.argsort(key, kind="mergesort")
        key = key[order]
        values = responses[on][order]
        change = np.flatnonzero(key[1:] != key[:-1]) + 1 if key.size else np.array([], dtype=np.int64)
        starts = np.r_[0, change]
        for start, end in zip(starts, np.r_[change, key.size]):
            table[int(key[start] // 8), int(key[start] % 8)] = float(np.median(values[start:end]))
    dose_medians, _counts = response_model.fit_dose_median(codes[train_mask], responses[train_mask])
    dose_table = np.full(8, np.nan, dtype=np.float64)
    for code, value in dose_medians.items():
        if 0 <= int(code) < 8:
            dose_table[int(code)] = float(value)
    dose_prediction = np.full(responses.shape[0], np.nan, dtype=np.float64)
    compound_prediction = np.full(responses.shape[0], np.nan, dtype=np.float64)
    nominal = usable
    dose_prediction[nominal] = dose_table[codes[nominal].astype(np.int64)]
    specific = table[compound_index[nominal], codes[nominal].astype(np.int64)]
    compound_prediction[nominal] = np.where(np.isfinite(specific), specific, dose_table[codes[nominal].astype(np.int64)])
    seen = np.zeros(n_compounds, dtype=bool)
    if np.any(train_mask):
        seen[np.unique(compound_index[train_mask])] = True
    return dose_prediction, compound_prediction, seen


def summarize_predictions(named, y, keep):
    """Separate per-seed scores from the score of the averaged prediction."""
    y = np.asarray(y, dtype=np.float64)[keep]
    per_seed = {}
    stack = []
    for name, predicted in named.items():
        metrics = interaction_network.regression_metrics(y, np.asarray(predicted)[keep])
        per_seed[name] = {"mae": metrics["mae"], "rmse": metrics["rmse"], "n": metrics["n"]}
        stack.append(np.asarray(predicted, dtype=np.float64))
    maes = np.asarray([item["mae"] for item in per_seed.values()], dtype=np.float64)
    rmses = np.asarray([item["rmse"] for item in per_seed.values()], dtype=np.float64)
    ensemble = np.mean(np.stack(stack, axis=0), axis=0)
    ensemble_metrics = interaction_network.regression_metrics(y, ensemble[keep])
    return {
        "per_seed": per_seed,
        "per_seed_mean": {"mae": float(np.mean(maes)), "rmse": float(np.mean(rmses))},
        "per_seed_sample_std": {
            "mae": float(np.std(maes, ddof=1)) if maes.size > 1 else 0.0,
            "rmse": float(np.std(rmses, ddof=1)) if rmses.size > 1 else 0.0,
        },
        "ensemble_prediction": {
            "mae": ensemble_metrics["mae"],
            "rmse": ensemble_metrics["rmse"],
            "n": ensemble_metrics["n"],
            "definition": "Metrics of the averaged prediction, not the average of per-seed metrics.",
        },
        "ensemble_values": ensemble,
    }


def two_way_difference(left, right, scaffold, donor, n_boot, rng, statistic):
    """Percentile interval for a difference under scaffold and donor resampling."""
    left = np.asarray(left, dtype=np.float64)
    right = np.asarray(right, dtype=np.float64)
    _codes, s_inv = np.unique(np.asarray(scaffold), return_inverse=True)
    _codes, d_inv = np.unique(np.asarray(donor), return_inverse=True)
    n_s = int(s_inv.max()) + 1
    n_d = int(d_inv.max()) + 1
    if statistic == "mae":
        value = np.abs(left) - np.abs(right)
    elif statistic == "rmse":
        value = None
    else:
        raise ValueError(statistic)
    flat = s_inv * n_d + d_inv
    counts = np.bincount(flat, minlength=n_s * n_d)
    present = counts > 0
    pair_s = np.repeat(np.arange(n_s), n_d)[present]
    pair_d = np.tile(np.arange(n_d), n_s)[present]
    counts = counts[present].astype(np.float64)
    if statistic == "mae":
        sums = np.bincount(flat, weights=value, minlength=n_s * n_d)[present]
        estimate = float(np.sum(sums) / np.sum(counts))
    else:
        estimate = float(np.sqrt(np.mean(np.square(left))) - np.sqrt(np.mean(np.square(right))))
        left_sums = np.bincount(flat, weights=np.square(left), minlength=n_s * n_d)[present]
        right_sums = np.bincount(flat, weights=np.square(right), minlength=n_s * n_d)[present]
    draws = []
    attempts = 0
    while len(draws) < int(n_boot) and attempts < int(n_boot) * 5:
        attempts += 1
        s_mult = np.bincount(rng.integers(0, n_s, size=n_s), minlength=n_s).astype(np.float64)
        d_mult = np.bincount(rng.integers(0, n_d, size=n_d), minlength=n_d).astype(np.float64)
        multiplier = s_mult[pair_s] * d_mult[pair_d]
        total = float(np.dot(multiplier, counts))
        if total <= 0:
            continue
        if statistic == "mae":
            draws.append(float(np.dot(multiplier, sums) / total))
        else:
            draws.append(float(np.sqrt(np.dot(multiplier, left_sums) / total) - np.sqrt(np.dot(multiplier, right_sums) / total)))
    if len(draws) < int(n_boot):
        raise RuntimeError("Cluster bootstrap did not produce enough nonempty draws")
    draws = np.asarray(draws, dtype=np.float64)
    if statistic == "mae":
        estimate = float(np.sum(sums) / np.sum(counts))
    return _interval(estimate, draws)


def scaffold_difference(left, right, scaffolds, n_boot, rng):
    """Resample compounds by scaffold, keeping every compound in a drawn scaffold."""
    left = np.asarray(left, dtype=np.float64)
    right = np.asarray(right, dtype=np.float64)
    _codes, inverse = np.unique(np.asarray(scaffolds), return_inverse=True)
    n_s = int(inverse.max()) + 1
    groups = [np.flatnonzero(inverse == index) for index in range(n_s)]
    estimate = float(np.mean(left) - np.mean(right))
    draws = np.empty(int(n_boot), dtype=np.float64)
    for draw in range(int(n_boot)):
        chosen = np.concatenate([groups[index] for index in rng.integers(0, n_s, size=n_s)])
        draws[draw] = float(np.mean(left[chosen]) - np.mean(right[chosen]))
    return _interval(estimate, draws)


def _interval(estimate, draws):
    return {
        "estimate": float(estimate),
        "percentile_2_5": float(np.percentile(draws, 2.5)),
        "percentile_97_5": float(np.percentile(draws, 97.5)),
        "n_bootstrap": int(draws.size),
    }


def permute_expression(expression, cell_index, mask, seed):
    """Give every evaluated cell one other cell's profile, fixed across rows."""
    matrix = np.array(expression, copy=True)
    present = np.unique(np.asarray(cell_index)[np.asarray(mask, dtype=bool)])
    if present.size < 2:
        raise AssertionError("Expression permutation needs at least two cells")
    rng = np.random.default_rng(seed)
    order = np.arange(present.size)
    shuffled = order
    for _attempt in range(32):
        shuffled = rng.permutation(order)
        if np.all(shuffled != order):
            break
    else:
        shuffled = np.roll(order, 1)
    if np.any(shuffled == order):
        raise AssertionError("Expression permutation left a cell with its own profile")
    matrix[present] = expression[present[shuffled]]
    return matrix, {
        "n_cells": int(present.size),
        "seed": int(seed),
        "fixed_within_cell": True,
        "labels_changed": False,
        "role": "exploratory_diagnostic",
    }


def assert_locked_partition(partition, manifest):
    keys = (
        "train_scaffolds", "val_scaffolds", "frozen_test_scaffolds",
        "train_donors", "val_donors", "frozen_test_donors",
    )
    for key in keys:
        if set(partition[key]) != set(manifest[key]):
            raise AssertionError(f"Split {key} does not match the locked pilot manifest")


def _development_record(record):
    forbidden = [key for key in record if str(key).startswith("exploratory")]
    if forbidden:
        raise AssertionError("Selection used the exploratory holdout")
    return record


def select_contrast_weight(fingerprint, expression, doses, responses, cell_index, compound_index,
                           train_index, masks, codes, contrast_index, config):
    candidates = []
    for weight in config.contrast_weights:
        model = build_factored(config, expression.shape[1], config.inference_seed)
        trained = fit_model(
            model, "factored", fingerprint, expression, doses, responses, cell_index,
            compound_index, train_index, masks, config, config.inference_seed,
            contrast_index, weight, config.select_epochs, config.select_patience,
        )
        slices = {}
        effects = []
        absolutes = []
        for name in DEVELOPMENT_SLICES:
            indices = np.flatnonzero(masks[name])
            predicted = predict_rows(
                model, "factored", fingerprint, expression, doses, cell_index, compound_index,
                indices, config.pilot.batch_size,
            )
            eligible = np.isfinite(responses[indices]) & np.isfinite(predicted)
            eligible &= (codes[indices] >= 0) & (codes[indices] < 8)
            if not np.any(eligible):
                raise AssertionError(f"Selection slice {name} has no eligible rows")
            absolute = interaction_network.regression_metrics(
                responses[indices][eligible], predicted[eligible]
            )
            eligible_mask = np.zeros(responses.shape[0], dtype=bool)
            eligible_mask[indices[eligible]] = True
            effect = cell_effect_details(
                responses, _place(responses.shape[0], indices, predicted),
                compound_index, cell_index, codes, eligible_mask,
            )
            slices[name] = {
                "mae": absolute["mae"],
                "rmse": absolute["rmse"],
                "cell_effect_mae": effect["cell_effect_mae"],
                "n": absolute["n"],
                "n_compounds": effect["n_compounds"],
            }
            effects.append(effect["cell_effect_mae"])
            absolutes.append(absolute["mae"])
        candidate = _development_record({
            "contrast_weight": float(weight),
            "seed": int(config.inference_seed),
            "best_validation_mae": trained["best_validation_mae"],
            "history": trained["history"],
            "mean_cell_effect_mae": float(np.mean(effects)),
            "mean_absolute_mae": float(np.mean(absolutes)),
            "slices": slices,
        })
        candidates.append(candidate)
        del model
    selected = min(candidates, key=lambda item: (
        item["mean_cell_effect_mae"], item["mean_absolute_mae"], item["contrast_weight"],
    ))
    return {
        "rule": ExperimentConfig().as_dict()["contrast_selection"],
        "candidates": candidates,
        "selected_contrast_weight": selected["contrast_weight"],
        "zero_weight_retained": True,
    }


def _place(n_rows, indices, values):
    predicted = np.full(n_rows, np.nan, dtype=np.float64)
    predicted[np.asarray(indices, dtype=np.int64)] = values
    return predicted


def _bundles(predictions):
    """Group seed-level arrays. Names look like 'full/1904'."""
    grouped = {}
    for name, values in predictions.items():
        family, _seed = name.split("/")
        grouped.setdefault(family, {})[name] = values
    return grouped


def assemble_slice(role, y, codes, compound_index, cell_index, scaffolds, donors, mask,
                   predictions, config, comparisons, rng, inference_name=None):
    """Score every model on one row set, then bootstrap the requested differences.

    ``predictions`` are aligned to ``np.flatnonzero(mask)``. Cell-effect error
    uses those same rows. Single-cell compound groups drop out of the compound
    count for every model together.
    """
    indices = np.flatnonzero(mask)
    y_slice = np.asarray(y, dtype=np.float64)[indices]
    keep, exclusions = shared_evaluation_mask(y_slice, codes[indices], predictions)
    rows = indices[keep]
    kept = np.zeros(y.shape[0], dtype=bool)
    kept[rows] = True
    effects = {}
    report = {"role": role, "exclusions": exclusions, "models": {}}
    for family, bundle in _bundles(predictions).items():
        summary = summarize_predictions(bundle, y_slice, keep)
        expected_n = int(keep.sum())
        if summary["ensemble_prediction"]["n"] != expected_n:
            raise AssertionError("Ensemble metrics used a different row set")
        if any(item["n"] != expected_n for item in summary["per_seed"].values()):
            raise AssertionError("Per-seed metrics used a different row set")
        per_seed_effects = {}
        for name, values in bundle.items():
            placed = _place(y.shape[0], indices, values)
            per_seed_effects[name] = cell_effect_details(
                y, placed, compound_index, cell_index, codes, kept
            )
        ensemble = summary.pop("ensemble_values")
        ensemble_effect = cell_effect_details(
            y, _place(y.shape[0], indices, ensemble), compound_index, cell_index, codes, kept
        )
        effect_values = [item["cell_effect_mae"] for item in per_seed_effects.values()]
        summary["per_seed_cell_effect_mae"] = {
            name: {"cell_effect_mae": item["cell_effect_mae"], "n_compounds": item["n_compounds"]}
            for name, item in per_seed_effects.items()
        }
        summary["per_seed_cell_effect_mean"] = float(np.mean(effect_values))
        summary["per_seed_cell_effect_sample_std"] = (
            float(np.std(np.asarray(effect_values, dtype=np.float64), ddof=1))
            if len(effect_values) > 1 else 0.0
        )
        summary["ensemble_cell_effect"] = {
            "cell_effect_mae": ensemble_effect["cell_effect_mae"],
            "n_compounds": ensemble_effect["n_compounds"],
            "definition": "Cell-effect error of the averaged prediction, not the average of per-seed cell-effect errors.",
        }
        if inference_name in bundle:
            checkpoint = summary["per_seed"][inference_name]
            summary["inference_checkpoint"] = {
                "mae": checkpoint["mae"],
                "rmse": checkpoint["rmse"],
                "n": checkpoint["n"],
                "cell_effect_mae": per_seed_effects[inference_name]["cell_effect_mae"],
                "n_compounds": per_seed_effects[inference_name]["n_compounds"],
                "definition": "Checkpoint loaded by the research inference CLI, scored on the shared rows.",
            }
        n_compounds = {item["n_compounds"] for item in per_seed_effects.values()}
        n_compounds.add(ensemble_effect["n_compounds"])
        if len(n_compounds) != 1:
            raise AssertionError("Cell-effect compound counts differ within a model family")
        effects[family] = {"ensemble": ensemble_effect, "ensemble_prediction": ensemble}
        report["models"][family] = summary
    compound_counts = {
        family: item["ensemble"]["n_compounds"] for family, item in effects.items()
    }
    if len(set(compound_counts.values())) != 1:
        raise AssertionError(f"Cell-effect compound counts differ between models: {compound_counts}")
    scaffold_rows = np.asarray(scaffolds)[compound_index[rows]]
    donor_rows = np.asarray(donors)[cell_index[rows]]
    report["differences"] = {}
    for label, left_name, right_name in comparisons:
        left_values = effects[left_name]["ensemble_prediction"]
        right_values = effects[right_name]["ensemble_prediction"]
        left_error = left_values[keep] - y_slice[keep]
        right_error = right_values[keep] - y_slice[keep]
        report["differences"][label] = {
            "mae": two_way_difference(
                left_error, right_error, scaffold_rows, donor_rows, config.bootstrap_draws, rng, "mae"
            ),
            "rmse": two_way_difference(
                left_error, right_error, scaffold_rows, donor_rows, config.bootstrap_draws, rng, "rmse"
            ),
            "cell_effect_mae": _cell_difference(effects, left_name, right_name, scaffolds, config, rng),
            "interpretation": "A negative estimate means the first model has lower error.",
        }
    return report


def _cell_difference(effects, left_name, right_name, scaffolds, config, rng):
    left = effects[left_name]["ensemble"]
    right = effects[right_name]["ensemble"]
    if left["compound_ids"] != right["compound_ids"]:
        raise AssertionError("Cell-effect compounds differ between models")
    if not left["compound_ids"]:
        raise AssertionError("Cell-effect comparison has no compounds")
    labels = [scaffolds[item] for item in left["compound_ids"]]
    interval = scaffold_difference(
        left["cell_effect_per_compound"], right["cell_effect_per_compound"],
        labels, config.bootstrap_draws, rng,
    )
    interval["dependence"] = (
        "Scaffolds are resampled. This does not recompute within-compound "
        "demeaning under a donor resample."
    )
    return interval


def run_experiment(config=None, warehouse=None, artifact_root=None, split_manifest=None):
    config = config or ExperimentConfig()
    root = Path(artifact_root or ARTIFACT_ROOT)
    if root.resolve() == interaction_network.ARTIFACT_ROOT.resolve():
        raise ValueError("Refusing to overwrite the interaction-network artifacts")
    manifest_path = Path(split_manifest or LOCKED_SPLIT)
    if not manifest_path.exists():
        raise FileNotFoundError(f"Locked split manifest is required: {manifest_path}")
    torch.set_num_threads(os.cpu_count() or 1)
    started = time.perf_counter()
    pilot_state = interaction_network.ARTIFACT_ROOT / "pilot" / "seed-1904" / "state.pt"
    pilot_state_hash = interaction_network.sha256_file(pilot_state) if pilot_state.exists() else None
    frame = interaction_network.load_frame(config.pilot, warehouse, artifact_root=root)
    partition = interaction_network.assign_partitions(
        frame["scaffolds"], frame["donor_groups"], frame["cell_index"],
        frame["compound_index"], config.pilot,
    )
    interaction_network.assert_split_separation(partition, frame["cell_index"], frame["compound_index"])
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert_locked_partition(partition, manifest)
    prepared_partition, schema, expression, train_cells, train_index = interaction_network.prepare_training(
        frame, config.pilot
    )
    assert_locked_partition(prepared_partition, manifest)
    partition = prepared_partition
    responses = np.asarray(frame["responses"], dtype=np.float64)
    doses = np.asarray(frame["doses"], dtype=np.float64)
    codes = response_model.dose_codes(doses)
    fingerprint = np.asarray(frame["fingerprints"], dtype=np.float32)
    constant = np.zeros_like(expression)
    contrast_index = build_contrast_index(
        responses, frame["cell_index"], frame["compound_index"], codes,
        frame["donor_groups"], partition["masks"]["train"],
    )
    protocol = config.as_dict()
    protocol["contrast_index"] = {
        "n_groups": contrast_index.n_groups,
        "n_observations": contrast_index.n_observations,
        "related_lines_not_used_as_extra_evidence": contrast_index.related_lines_not_used_as_extra_evidence,
        "held_out_labels_used": False,
    }
    protocol["split_manifest_sha256"] = interaction_network.sha256_file(manifest_path)
    root.mkdir(parents=True, exist_ok=True)
    (root / "protocol.json").write_text(json.dumps(protocol, indent=2), encoding="utf-8")
    print("Selecting the contrast weight on development data", file=sys.stderr)
    selection = select_contrast_weight(
        fingerprint, expression, doses, responses, frame["cell_index"], frame["compound_index"],
        train_index, partition["masks"], codes, contrast_index, config,
    )
    selected_weight = float(selection["selected_contrast_weight"])
    print(f"Selected contrast weight {selected_weight:g}", file=sys.stderr)
    jobs = [
        ("drug_dose", "drug-dose", "drug_dose", expression, 0.0),
        ("full", "full", "interaction", expression, 0.0),
        ("constant_cell", "constant-cell", "interaction", constant, 0.0),
        ("factored_w0", "factored-contrast-0", "factored", expression, 0.0),
    ]
    if selected_weight != 0.0:
        jobs.append((
            "factored_selected", f"factored-contrast-{selected_weight:g}",
            "factored", expression, selected_weight,
        ))
    trained = {}
    checkpoints = {}
    training_runs = {}
    for family, directory_name, kind, used_expression, weight in jobs:
        trained[family] = {}
        checkpoints[family] = {}
        for seed in config.seeds:
            print(f"Training {family} seed {seed}", file=sys.stderr)
            if kind == "drug_dose":
                model = build_drug_dose(config, seed)
            elif kind == "factored":
                model = build_factored(config, expression.shape[1], seed)
            else:
                model = interaction_network.build_model(config.pilot, expression.shape[1], seed, True)
            result = fit_model(
                model, kind, fingerprint, used_expression, doses, responses, frame["cell_index"],
                frame["compound_index"], train_index, partition["masks"], config, seed,
                contrast_index, weight, config.pilot.max_epochs, config.pilot.patience,
            )
            directory = root / directory_name / f"seed-{seed}"
            _save_model(
                directory, model, kind, family, schema, config, frame, partition, result, weight,
                "constant_training_mean" if family == "constant_cell" else "observed",
            )
            trained[family][seed] = {"model": model, "kind": kind, "expression": used_expression, "result": result}
            checkpoints[family][seed] = str(directory)
            training_runs.setdefault(family, {})[str(seed)] = {
                "parameters": result["parameters"],
                "contrast_weight": result["contrast_weight"],
                "best_validation_mae": result["best_validation_mae"],
                "epochs_ran": len(result["history"]),
                "history": result["history"],
            }
    dose_prediction, compound_prediction, seen_compound = training_reference_predictions(
        responses, frame["compound_index"], codes, partition["masks"]["train"]
    )
    _assert_reference_matches_diagnostic(frame, partition, compound_prediction, seen_compound)
    rng = np.random.default_rng(config.bootstrap_seed)
    development = {}
    exploratory = {}
    for slice_name in DEVELOPMENT_SLICES + EXPLORATORY_SLICES:
        print(f"Scoring {slice_name}", file=sys.stderr)
        report = _score_named_slice(
            slice_name, frame, responses, codes, doses, fingerprint, expression, constant,
            trained, dose_prediction, compound_prediction, seen_compound, partition, config, rng,
        )
        if slice_name in DEVELOPMENT_SLICES:
            development[slice_name] = report
        else:
            exploratory[slice_name] = report
    permutation = _permutation_diagnostic(
        frame, responses, codes, fingerprint, expression, trained, partition, config, rng,
    )
    inference_dir = Path(checkpoints["full"][config.inference_seed])
    reload_match = _reload_matches(
        inference_dir, trained["full"][config.inference_seed]["model"], fingerprint, expression,
        doses, frame, partition,
    )
    elapsed = time.perf_counter() - started
    payload = {
        "experiment_id": EXPERIMENT_ID,
        "endpoint": interaction_network.ENDPOINT,
        "exposure_time": None,
        "patient_response_inference": False,
        "protocol": protocol,
        "contrast_weight_selection": selection,
        "selected_contrast_weight": selected_weight,
        "training_runs": training_runs,
        "factored_selected_is_zero_weight_control": selected_weight == 0.0,
        "checkpoints": {family: {str(seed): path for seed, path in seeds.items()}
                        for family, seeds in checkpoints.items()},
        "inference_checkpoint": checkpoints["full"][config.inference_seed],
        "inference_reload_matches_training_prediction": reload_match,
        "development": development,
        "expression_permutation": permutation,
        "exploratory_frozen_holdout": {
            "used_for_selection": False,
            "used_for_early_stopping": False,
            "slices": exploratory,
        },
        "pilot_checkpoint_unchanged_sha256": pilot_state_hash,
        "hardware": interaction_network.hardware_record(),
        "elapsed_seconds": elapsed,
        "peak_rss_mib": interaction_network.peak_rss_mib(),
        "conclusion": _conclusion(development, permutation),
    }
    if pilot_state.exists() and interaction_network.sha256_file(pilot_state) != pilot_state_hash:
        raise AssertionError("The existing pilot checkpoint was modified")
    (root / "metrics.json").write_text(
        json.dumps(interaction_network._jsonable(payload), indent=2), encoding="utf-8"
    )
    text = format_report(payload)
    (root / "report.txt").write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return payload


def _assert_reference_matches_diagnostic(frame, partition, compound_prediction, seen_compound):
    diagnostic = interaction_network.compound_dose_reference(frame, partition)
    codes = response_model.dose_codes(frame["doses"])
    for name in DEVELOPMENT_SLICES:
        rows = np.flatnonzero(partition["masks"][name] & (codes >= 0) & (codes < 8))
        finite = np.isfinite(compound_prediction[rows]) & np.isfinite(frame["responses"][rows])
        metrics = interaction_network.regression_metrics(
            frame["responses"][rows][finite], compound_prediction[rows][finite]
        )
        published = diagnostic[name]["rows"]
        if abs(metrics["mae"] - published["mae"]) > 1e-8 or metrics["n"] != published["n"]:
            raise AssertionError("Compound-dose reference does not match the training-only diagnostic")
        seen = seen_compound[frame["compound_index"][rows]]
        if abs(float(np.mean(seen)) - diagnostic[name]["fraction_rows_with_training_compound"]) > 1e-8:
            raise AssertionError("Training-compound coverage does not match the diagnostic")


def _score_named_slice(slice_name, frame, responses, codes, doses, fingerprint, expression, constant,
                       trained, dose_prediction, compound_prediction, seen_compound, partition,
                       config, rng):
    mask = partition["masks"][slice_name]
    indices = np.flatnonzero(mask)
    predictions = {
        "dose_median/0": dose_prediction[indices],
        "compound_dose_median/0": compound_prediction[indices],
    }
    for family, seeds in trained.items():
        for seed, item in seeds.items():
            predictions[f"{family}/{seed}"] = predict_rows(
                item["model"], item["kind"], fingerprint, item["expression"], doses,
                frame["cell_index"], frame["compound_index"], indices, config.pilot.batch_size,
            )
    comparisons = [
        ("full_minus_drug_dose", "full", "drug_dose"),
        ("constant_cell_minus_drug_dose", "constant_cell", "drug_dose"),
        ("full_minus_constant_cell", "full", "constant_cell"),
        ("factored_w0_minus_drug_dose", "factored_w0", "drug_dose"),
    ]
    if any(name.startswith("factored_selected/") for name in predictions):
        comparisons.append(("factored_selected_minus_drug_dose", "factored_selected", "drug_dose"))
        comparisons.append(("factored_selected_minus_factored_w0", "factored_selected", "factored_w0"))
    report = assemble_slice(
        SLICE_ROLE[slice_name], responses, codes, frame["compound_index"], frame["cell_index"],
        frame["scaffolds"], frame["donor_groups"], mask, predictions, config, comparisons, rng,
        inference_name=f"full/{config.inference_seed}",
    )
    kept_rows = np.flatnonzero(mask)[
        shared_evaluation_mask(responses[indices], codes[indices], predictions)[0]
    ]
    report["fraction_evaluated_rows_with_training_compound"] = float(np.mean(
        seen_compound[frame["compound_index"][kept_rows]]
    ))
    report["reference_fallback"] = (
        "The compound-and-dose median uses the training per-dose median when "
        "the compound is absent from training."
    )
    return report


def _permutation_diagnostic(frame, responses, codes, fingerprint, expression, trained, partition,
                            config, rng):
    report = {
        "role": "exploratory_diagnostic",
        "description": (
            "Profiles are swapped between evaluation cells and then held fixed "
            "across drugs and doses. Response labels are not shuffled."
        ),
        "slices": {},
    }
    for slice_name in DEVELOPMENT_SLICES:
        mask = partition["masks"][slice_name]
        permuted, note = permute_expression(expression, frame["cell_index"], mask, config.permutation_seed)
        indices = np.flatnonzero(mask)
        predictions = {}
        for seed, item in trained["full"].items():
            predictions[f"permuted/{seed}"] = predict_rows(
                item["model"], "interaction", fingerprint, permuted, frame["doses"],
                frame["cell_index"], frame["compound_index"], indices, config.pilot.batch_size,
            )
            predictions[f"full/{seed}"] = predict_rows(
                item["model"], "interaction", fingerprint, expression, frame["doses"],
                frame["cell_index"], frame["compound_index"], indices, config.pilot.batch_size,
            )
        scored = assemble_slice(
            "exploratory_expression_permutation", responses, codes, frame["compound_index"],
            frame["cell_index"], frame["scaffolds"], frame["donor_groups"], mask, predictions,
            config, [("permuted_minus_full", "permuted", "full")], rng,
        )
        scored["permutation"] = note
        report["slices"][slice_name] = scored
    return report


def _save_model(directory, model, kind, family, schema, config, frame, partition, result, weight,
                expression_mode):
    extra = {
        "role": "expression_contribution",
        "family": family,
        "kind": kind,
        "contrast_weight": weight,
        "training": result,
        "train_donors": sorted(partition["train_donors"]),
        "patient_response_inference": False,
    }
    if kind == "interaction":
        interaction_network.save_checkpoint(
            directory, model, schema, config.pilot, frame, extra, partition, expression_mode
        )
        return
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    state_path = directory / "state.pt"
    torch.save(model.state_dict(), state_path)
    digest = interaction_network.sha256_file(state_path)
    if int(np.asarray(frame["fingerprints"]).shape[1]) != int(config.pilot.n_bits):
        raise ValueError("Fingerprint width does not match the checkpoint settings")
    cell_expression = schema.transform(frame["cell_matrix"])
    train_scaffolds = set(partition["train_scaffolds"])
    compound_train = np.asarray([scaffold in train_scaffolds for scaffold in frame["scaffolds"]])
    array_path = directory / "arrays.npz"
    np.savez_compressed(
        array_path,
        gene_index=schema.gene_index,
        gene_median=schema.median,
        gene_mean=schema.mean,
        gene_std=schema.std,
        cell_expression=cell_expression,
        train_fingerprints=np.asarray(frame["fingerprints"][compound_train], dtype=np.float32),
    )
    arrays_digest = interaction_network.sha256_file(array_path)
    doses = np.asarray(frame["doses"], dtype=np.float64)
    train_rows = partition["masks"]["train"]
    metadata = {
        "model_version": EXPERIMENT_ID,
        "endpoint": interaction_network.ENDPOINT,
        "exposure_time": None,
        "patient_response_inference": False,
        "architecture": {
            "family": "drug_dose_net" if kind == "drug_dose" else "factored_response_net",
            "n_bits": config.pilot.n_bits,
            "n_genes": len(schema.gene_ids),
            "drug_dim": config.pilot.drug_dim,
            "cell_dim": config.pilot.cell_dim,
            "dose_dim": config.pilot.dose_dim,
            "inter_dim": config.pilot.inter_dim,
            "hidden": config.pilot.hidden,
            "dropout": config.pilot.dropout,
        },
        "expression_mode": expression_mode,
        "contrast_weight": weight,
        "gene_ids": list(schema.gene_ids),
        "cell_labels": list(frame["cell_labels"]),
        "cell_donors": list(frame["donor_groups"]),
        "cell_in_training": [donor in set(partition["train_donors"]) for donor in frame["donor_groups"]],
        "state_sha256": digest,
        "arrays_sha256": arrays_digest,
        "dose_training_min_uM": float(np.min(doses[train_rows])),
        "dose_training_max_uM": float(np.max(doses[train_rows])),
        "extra": interaction_network._jsonable(extra),
    }
    (directory / "checkpoint.json").write_text(json.dumps(metadata), encoding="utf-8")
    (directory / "state.pt.sha256").write_text(digest + "\n", encoding="utf-8")
    interaction_network.write_inference_manifest(directory)


def _reload_matches(directory, model, fingerprint, expression, doses, frame, partition):
    predictor = interaction_network.load_predictor(directory)
    indices = np.flatnonzero(partition["masks"]["val_scaffold"])[:32]
    expected = predict_rows(
        model, "interaction", fingerprint, expression, doses, frame["cell_index"],
        frame["compound_index"], indices, 32,
    )
    drug = fingerprint[frame["compound_index"][indices]]
    cell = expression[frame["cell_index"][indices]]
    got = predictor.predict_rows(drug, cell, doses[indices])
    return bool(np.allclose(got, expected, rtol=1e-5, atol=1e-5))


def _seed_mae_improved(report, left_family, right_family):
    left = report["models"][left_family]["per_seed"]
    right = report["models"][right_family]["per_seed"]
    improved = []
    for name, metrics in left.items():
        _family, seed = name.split("/")
        other = right[f"{right_family}/{seed}"]
        improved.append(metrics["mae"] < other["mae"])
    return all(improved), improved


def _interval_negative(report, label, metric):
    difference = report["differences"][label][metric]
    return difference["percentile_97_5"] < 0, difference


def _conclusion(development, permutation):
    """Apply the pre-specified expression rule. Do not add slices after the fact."""
    required = ("val_scaffold", "val_both")
    parts = []
    gates = []
    for name in required:
        report = development[name]
        drug_ok, drug_difference = _interval_negative(report, "full_minus_drug_dose", "mae")
        constant_ok, constant_difference = _interval_negative(report, "full_minus_constant_cell", "mae")
        seeds_ok, seed_flags = _seed_mae_improved(report, "full", "drug_dose")
        permuted = permutation["slices"][name]["differences"]["permuted_minus_full"]["mae"]
        permutation_hurts = permuted["estimate"] > 0
        gates.append(drug_ok and constant_ok and seeds_ok and permutation_hurts)
        parts.append({
            "slice": name,
            "full_minus_drug_dose_mae": drug_difference,
            "full_minus_constant_cell_mae": constant_difference,
            "both_seeds_lower_mae_than_drug_dose": seeds_ok,
            "seed_improved": seed_flags,
            "permuted_expression_mae_increase": permuted["estimate"],
            "gate_passed": gates[-1],
        })
    passed = all(gates)
    if passed:
        text = (
            "Pretreatment expression adds reproducible absolute-error value beyond "
            "drug and dose on the unseen-scaffold development slices under the "
            "pre-specified rule."
        )
    else:
        text = (
            "Pretreatment expression does not add reproducible absolute-error value "
            "beyond drug and dose on the unseen-scaffold development slices under "
            "the pre-specified rule."
        )
    return {
        "rule": ExperimentConfig().as_dict()["expression_claim_rule"],
        "summary": text,
        "expression_adds_reproducible_value": passed,
        "required_slices": parts,
    }


def format_report(payload):
    lines = [
        f"{payload['experiment_id']}",
        payload["conclusion"]["summary"],
        f"Inference checkpoint: {payload['inference_checkpoint']}",
        f"Reload matches training predictions: {payload['inference_reload_matches_training_prediction']}",
        f"Selected contrast weight: {payload['selected_contrast_weight']}",
        f"Elapsed seconds: {payload['elapsed_seconds']:.1f}",
        f"Peak RSS MiB: {payload['peak_rss_mib']}",
        "",
    ]
    for heading, block in (
        ("Development", payload["development"]),
        ("Exploratory frozen holdout", payload["exploratory_frozen_holdout"]["slices"]),
    ):
        lines.append(heading)
        for name, report in block.items():
            lines.append(f"  {name} ({report['role']}) n={report['exclusions']['n_evaluated']}")
            lines.append(
                "    excluded "
                f"label {report['exclusions']['excluded_nonfinite_label']}, "
                f"dose {report['exclusions']['excluded_off_grid_dose']}, "
                f"prediction {report['exclusions']['excluded_nonfinite_prediction']}"
            )
            for model, metrics in report["models"].items():
                ensemble = metrics["ensemble_prediction"]
                lines.append(
                    f"    {model}: ensemble MAE {ensemble['mae']:.4f} RMSE {ensemble['rmse']:.4f}; "
                    f"per-seed mean MAE {metrics['per_seed_mean']['mae']:.4f} "
                    f"sample std {metrics['per_seed_sample_std']['mae']:.4f}; "
                    f"cell-effect {metrics['ensemble_cell_effect']['cell_effect_mae']:.4f}"
                )
                if "inference_checkpoint" in metrics:
                    checkpoint = metrics["inference_checkpoint"]
                    lines.append(
                        f"      inference checkpoint MAE {checkpoint['mae']:.4f} "
                        f"RMSE {checkpoint['rmse']:.4f} "
                        f"cell-effect {checkpoint['cell_effect_mae']:.4f}"
                    )
            for label, difference in report["differences"].items():
                mae = difference["mae"]
                lines.append(
                    f"    {label} MAE {mae['estimate']:.4f} "
                    f"[{mae['percentile_2_5']:.4f}, {mae['percentile_97_5']:.4f}]"
                )
        lines.append("")
    lines.append("Expression permutation is an exploratory diagnostic.")
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    run = commands.add_parser("run", help="run the locked-split expression experiment")
    run.add_argument("--warehouse", default=str(response_model.prism_loader.DEFAULT_WAREHOUSE))
    run.add_argument("--output", default=str(ARTIFACT_ROOT))
    run.add_argument("--split-manifest", default=str(LOCKED_SPLIT))
    args = parser.parse_args(argv)
    if args.command == "run":
        run_experiment(warehouse=args.warehouse, artifact_root=args.output, split_manifest=args.split_manifest)
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
