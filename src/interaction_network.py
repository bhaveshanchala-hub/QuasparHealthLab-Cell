"""Train a drug–cell–dose interaction network on PRISM HTS002.

The network is a conventional two-tower model: Morgan fingerprints, pretreatment
expression, and log10 concentration are encoded separately, then concatenated
with elementwise drug×cell, drug×dose, and cell×dose features. It is an
established interaction architecture being evaluated for QHL, not a new
biological equation, a cell simulator, or a patient-treatment system.

The output is the PRISM log2 fold change relative to DMSO. Exposure duration
is not documented for this screen and is not predicted.

Hyperparameters are chosen on development validation scaffolds and donor
groups only. The previously inspected frozen holdout is scored afterward and
is labeled exploratory. Reshuffling that holdout is not a new confirmation set.
"""

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem, RDLogger
from torch import nn

import response_model


RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_ROOT = ROOT / ".data-cache" / "interaction"
MODEL_VERSION = "qhl-hts002-interaction-0.1.0-pilot"
ENDPOINT = "PRISM log2 fold change relative to DMSO"
PUBLIC_REJECTION = (
    "Input rejected. Check the documented structure, dose, cell, and file requirements.\n"
)
GENE_NAMESPACE = "depmap_24q4_symbol_entrez"
# Frame files store raw pretreatment expression and Morgan bits. Gene selection
# is fit later, from the training cells only, and is not baked into the cache.
FRAME_CACHE_SCHEMA = 1
INFERENCE_MANIFEST_FILES = ("state.pt", "arrays.npz", "checkpoint.json")
MORGAN_INCLUDE_CHIRALITY = False


class TrainConfig:
    """Pre-specified pilot settings. The frozen test split does not choose them."""

    def __init__(self, **overrides):
        self.seed = 1904
        self.outer_test_fraction = 0.30
        self.validation_fraction = 0.20
        self.n_bits = 512
        self.radius = 2
        self.gene_keep = 256
        self.baseline_gene_keep = 1024
        self.baseline_components = 32
        self.baseline_alpha = 1.0
        self.drug_dim = 32
        self.cell_dim = 32
        self.dose_dim = 16
        self.inter_dim = 32
        self.hidden = 64
        self.dropout = 0.1
        self.weight_decay = 1e-4
        self.learning_rate = 1e-3
        self.batch_size = 4096
        self.max_epochs = 6
        self.patience = 2
        self.select_epochs = 2
        self.huber_delta = 1.0
        self.gradient_clip = 5.0
        self.losses = ("mse", "huber")
        self.seeds = (1904, 1911)
        self.tanimoto_flag = 0.30
        self.check_rows = 8192
        self.check_epochs = 3
        for key, value in overrides.items():
            if not hasattr(self, key):
                raise TypeError(f"Unknown setting {key}")
            setattr(self, key, value)

    def as_dict(self):
        return {
            key: getattr(self, key)
            for key in (
                "seed", "outer_test_fraction", "validation_fraction", "n_bits", "radius",
                "gene_keep", "baseline_gene_keep", "baseline_components", "baseline_alpha",
                "drug_dim", "cell_dim", "dose_dim", "inter_dim", "hidden", "dropout",
                "weight_decay", "learning_rate", "batch_size", "max_epochs", "patience",
                "select_epochs", "huber_delta", "gradient_clip", "losses", "seeds",
                "tanimoto_flag", "check_rows", "check_epochs",
            )
        }


class GeneSchema:
    """Variance filter and z-score fit on one set of cell lines."""

    def __init__(self, gene_index, gene_ids, median, mean, std):
        self.gene_index = np.asarray(gene_index, dtype=np.int64)
        self.gene_ids = list(gene_ids)
        self.median = np.asarray(median, dtype=np.float64)
        self.mean = np.asarray(mean, dtype=np.float64)
        self.std = np.asarray(std, dtype=np.float64)

    @classmethod
    def fit(cls, matrix, gene_ids, keep):
        matrix = np.asarray(matrix, dtype=np.float64)
        if matrix.ndim != 2 or matrix.shape[0] < 2:
            raise ValueError("Gene selection needs at least two training cell lines")
        if len(gene_ids) != matrix.shape[1]:
            raise ValueError("Gene identifiers do not match the expression matrix")
        with np.errstate(invalid="ignore"):
            median = np.nanmedian(matrix, axis=0)
        usable = np.isfinite(median)
        imputed = np.where(np.isfinite(matrix), matrix, median)
        variance = np.zeros(matrix.shape[1], dtype=np.float64)
        variance[usable] = imputed[:, usable].var(axis=0)
        selectable = np.flatnonzero(usable & (variance > 0))
        if selectable.size == 0:
            raise ValueError("No gene varies across the training cell lines")
        order = selectable[np.argsort(-variance[selectable], kind="mergesort")]
        chosen = order[: min(int(keep), int(order.size))]
        selected = imputed[:, chosen]
        mean = selected.mean(axis=0)
        std = selected.std(axis=0)
        std[std < 1e-8] = 1.0
        ids = [gene_ids[int(index)] for index in chosen]
        return cls(chosen, ids, median[chosen], mean, std)

    def transform(self, matrix):
        matrix = np.asarray(matrix, dtype=np.float64)
        selected = matrix[:, self.gene_index]
        filled = np.where(np.isfinite(selected), selected, self.median)
        return ((filled - self.mean) / self.std).astype(np.float32)


def fit_gene_schema(matrix, train_positions, gene_ids, keep):
    positions = np.asarray(train_positions, dtype=np.int64)
    if positions.size < 2 or np.unique(positions).size != positions.size:
        raise ValueError("Training cell positions must be unique and contain two lines")
    return GeneSchema.fit(np.asarray(matrix)[positions], gene_ids, keep)


def assert_preprocessing_provenance(matrix, train_positions, gene_ids, keep, schema):
    """Held-out cell profiles must not change the stored gene schema."""
    again = fit_gene_schema(matrix, train_positions, gene_ids, keep)
    if not np.array_equal(schema.gene_index, again.gene_index):
        raise AssertionError("Stored gene selection does not match the training cells")
    if not np.allclose(schema.mean, again.mean) or not np.allclose(schema.median, again.median):
        raise AssertionError("Stored gene scaling does not match the training cells")
    mutated = np.array(matrix, copy=True, dtype=np.float64)
    holdout = np.ones(mutated.shape[0], dtype=bool)
    holdout[np.asarray(train_positions, dtype=np.int64)] = False
    if not np.any(holdout):
        raise AssertionError("Preprocessing provenance needs held-out cell lines")
    mutated[holdout] = 12345.0
    protected = fit_gene_schema(mutated, train_positions, gene_ids, keep)
    if not np.array_equal(schema.gene_index, protected.gene_index):
        raise AssertionError("Held-out cell lines changed gene selection")
    if not np.allclose(schema.mean, protected.mean) or not np.allclose(schema.std, protected.std):
        raise AssertionError("Held-out cell lines changed gene scaling")


def _membership(row_codes, allowed_codes, width):
    table = np.zeros(width, dtype=bool)
    table[np.asarray(list(allowed_codes), dtype=np.int64)] = True
    return table[row_codes]


def assign_partitions(scaffolds, donor_groups, cell_index, compound_index, config):
    """Split scaffolds and donor groups without separating a compound or a donor.

    The outer split uses the same seeds as the inspected frozen comparison.
    Validation groups are carved only from the development side of that split.
    """
    scaffolds = list(scaffolds)
    donor_groups = list(donor_groups)
    if len(donor_groups) == 0 or len(scaffolds) == 0:
        raise ValueError("Partition needs scaffolds and donor groups")
    development_scaffolds, frozen_scaffolds = response_model.holdout_ids(
        scaffolds, config.seed, config.outer_test_fraction
    )
    development_donors, frozen_donors = response_model.holdout_ids(
        donor_groups, config.seed + 1, config.outer_test_fraction
    )
    train_scaffolds, validation_scaffolds = response_model.holdout_ids(
        development_scaffolds, config.seed + 3, config.validation_fraction
    )
    train_donors, validation_donors = response_model.holdout_ids(
        development_donors, config.seed + 4, config.validation_fraction
    )
    scaffold_labels = sorted(set(scaffolds))
    donor_labels = sorted(set(donor_groups))
    scaffold_code = {label: index for index, label in enumerate(scaffold_labels)}
    donor_code = {label: index for index, label in enumerate(donor_labels)}
    compound_scaffold = np.asarray([scaffold_code[label] for label in scaffolds], dtype=np.int32)
    cell_donor = np.asarray([donor_code[label] for label in donor_groups], dtype=np.int32)
    row_scaffold = compound_scaffold[np.asarray(compound_index, dtype=np.int64)]
    row_donor = cell_donor[np.asarray(cell_index, dtype=np.int64)]

    def codes(labels, lookup):
        return {lookup[label] for label in labels}

    train_s = codes(train_scaffolds, scaffold_code)
    val_s = codes(validation_scaffolds, scaffold_code)
    frozen_s = codes(frozen_scaffolds, scaffold_code)
    train_d = codes(train_donors, donor_code)
    val_d = codes(validation_donors, donor_code)
    frozen_d = codes(frozen_donors, donor_code)
    development_d = train_d | val_d
    development_s = train_s | val_s
    masks = {
        "train": _membership(row_scaffold, train_s, len(scaffold_labels))
        & _membership(row_donor, train_d, len(donor_labels)),
        "val_scaffold": _membership(row_scaffold, val_s, len(scaffold_labels))
        & _membership(row_donor, train_d, len(donor_labels)),
        "val_donor": _membership(row_scaffold, train_s, len(scaffold_labels))
        & _membership(row_donor, val_d, len(donor_labels)),
        "val_both": _membership(row_scaffold, val_s, len(scaffold_labels))
        & _membership(row_donor, val_d, len(donor_labels)),
        "exploratory_scaffold": _membership(row_scaffold, frozen_s, len(scaffold_labels))
        & _membership(row_donor, development_d, len(donor_labels)),
        "exploratory_donor": _membership(row_scaffold, development_s, len(scaffold_labels))
        & _membership(row_donor, frozen_d, len(donor_labels)),
        "exploratory_both": _membership(row_scaffold, frozen_s, len(scaffold_labels))
        & _membership(row_donor, frozen_d, len(donor_labels)),
    }
    return {
        "train_scaffolds": set(train_scaffolds),
        "val_scaffolds": set(validation_scaffolds),
        "frozen_test_scaffolds": set(frozen_scaffolds),
        "train_donors": set(train_donors),
        "val_donors": set(validation_donors),
        "frozen_test_donors": set(frozen_donors),
        "masks": masks,
        "compound_scaffold": scaffolds,
        "cell_donor": donor_groups,
    }


def assert_split_separation(partition, cell_index, compound_index):
    """Donor groups and compound scaffolds occupy one partition each."""
    scaffold_sets = (
        partition["train_scaffolds"],
        partition["val_scaffolds"],
        partition["frozen_test_scaffolds"],
    )
    donor_sets = (
        partition["train_donors"],
        partition["val_donors"],
        partition["frozen_test_donors"],
    )
    for left in range(3):
        for right in range(left + 1, 3):
            if not scaffold_sets[left].isdisjoint(scaffold_sets[right]):
                raise AssertionError("Scaffold partitions overlap")
            if not donor_sets[left].isdisjoint(donor_sets[right]):
                raise AssertionError("Donor partitions overlap")
    scaffolds = partition["compound_scaffold"]
    if set(scaffolds) != set().union(*scaffold_sets):
        raise AssertionError("Scaffold partitions do not cover every compound")
    donors = partition["cell_donor"]
    if set(donors) != set().union(*donor_sets):
        raise AssertionError("Donor partitions do not cover every cell line")
    occupied = {}
    for group, labels in (
        ("train", partition["train_donors"]),
        ("validation", partition["val_donors"]),
        ("frozen_test", partition["frozen_test_donors"]),
    ):
        for label in labels:
            if label in occupied:
                raise AssertionError("A donor group was split")
            occupied[label] = group
    for index, label in enumerate(donors):
        if occupied[label] != occupied[donors[index]]:
            raise AssertionError("Cells that share a donor were split")
    scaffold_owner = {}
    for group, labels in (
        ("train", partition["train_scaffolds"]),
        ("validation", partition["val_scaffolds"]),
        ("frozen_test", partition["frozen_test_scaffolds"]),
    ):
        for label in labels:
            if label in scaffold_owner:
                raise AssertionError("A scaffold was assigned twice")
            scaffold_owner[label] = group
    compound_index = np.asarray(compound_index, dtype=np.int64)
    cell_index = np.asarray(cell_index, dtype=np.int64)
    row_key = compound_index * (len(donors) + 1) + cell_index
    train = partition["masks"]["train"]
    for name, mask in partition["masks"].items():
        if name == "train":
            continue
        if np.any(train & mask):
            raise AssertionError(f"Training rows overlap {name}")
    order = np.argsort(row_key, kind="mergesort")
    sorted_key = row_key[order]
    if sorted_key.size:
        change = np.flatnonzero(np.diff(sorted_key)) + 1
        starts = np.r_[0, change]
        ends = np.r_[change, sorted_key.size]
        owners = np.zeros(train.shape[0], dtype=np.int16)
        for code, name in enumerate((
            "train", "val_scaffold", "val_donor", "val_both",
            "exploratory_scaffold", "exploratory_donor", "exploratory_both",
        )):
            owners[partition["masks"][name]] = code + 1
        for start, end in zip(starts, ends):
            group = owners[order[start:end]]
            if np.any(group == 0) or np.any(group != group[0]):
                raise AssertionError("Duplicate compound-cell observations were separated")


class InteractionNet(nn.Module):
    """Fingerprint, expression, and dose encoders with explicit interactions.

    ``use_interactions=False`` only removes the explicit product features.
    The nonlinear head still receives concatenated embeddings, so that switch
    is not an additive ablation.
    """

    def __init__(self, n_bits, n_genes, drug_dim=32, cell_dim=32, dose_dim=16,
                 inter_dim=32, hidden=64, dropout=0.1, use_interactions=True):
        super().__init__()
        self.use_interactions = bool(use_interactions)
        self.drug = _mlp(n_bits, hidden, drug_dim, dropout)
        self.cell = _mlp(n_genes, hidden, cell_dim, dropout)
        self.dose = _mlp(1, max(16, dose_dim), dose_dim, dropout)
        fusion = drug_dim + cell_dim + dose_dim
        if self.use_interactions:
            self.drug_proj = nn.Linear(drug_dim, inter_dim)
            self.cell_proj = nn.Linear(cell_dim, inter_dim)
            self.dose_proj = nn.Linear(dose_dim, inter_dim)
            fusion += 3 * inter_dim
        self.head = nn.Sequential(
            nn.Linear(fusion, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, fingerprint, expression, log_dose):
        drug = self.drug(fingerprint)
        cell = self.cell(expression)
        dose = self.dose(log_dose)
        parts = [drug, cell, dose]
        if self.use_interactions:
            drug_i = self.drug_proj(drug)
            cell_i = self.cell_proj(cell)
            dose_i = self.dose_proj(dose)
            parts.extend((drug_i * cell_i, drug_i * dose_i, cell_i * dose_i))
        return self.head(torch.cat(parts, dim=-1)).squeeze(-1)


def _mlp(in_dim, hidden, out_dim, dropout):
    return nn.Sequential(
        nn.Linear(int(in_dim), int(hidden)),
        nn.ReLU(),
        nn.Dropout(dropout),
        nn.Linear(int(hidden), int(out_dim)),
    )


def _loss(name, delta):
    if name == "mse":
        return nn.MSELoss()
    if name == "huber":
        return nn.HuberLoss(delta=delta)
    raise ValueError("Unsupported loss")


def _seed(seed):
    np.random.seed(int(seed))
    torch.manual_seed(int(seed))


def _batches(indices, batch_size, generator, shuffle):
    indices = np.asarray(indices, dtype=np.int64)
    order = generator.permutation(indices.size) if shuffle else np.arange(indices.size)
    ordered = indices[order]
    for start in range(0, ordered.size, batch_size):
        yield ordered[start:start + batch_size]


def _forward_batch(model, fingerprint, expression, doses, cell_index, compound_index, rows):
    drug = torch.from_numpy(fingerprint[compound_index[rows]])
    cell = torch.from_numpy(expression[cell_index[rows]])
    log_dose = torch.from_numpy(np.log10(doses[rows]).astype(np.float32)[:, None])
    return model(drug, cell, log_dose)


def train_network(model, fingerprint, expression, doses, responses, cell_index,
                  compound_index, train_index, validation_masks, config, seed, loss_name,
                  max_epochs, patience):
    """Fit one seed. Early stopping reads development validation only."""
    _seed(seed)
    model.to("cpu")
    criterion = _loss(loss_name, config.huber_delta)
    optimizer = torch.optim.AdamW(
        model.parameters(), lr=config.learning_rate, weight_decay=config.weight_decay
    )
    generator = np.random.default_rng(seed)
    best_state = {key: value.detach().cpu().clone() for key, value in model.state_dict().items()}
    best_score = math_inf()
    waited = 0
    history = []
    y = np.asarray(responses, dtype=np.float32)
    for epoch in range(int(max_epochs)):
        model.train()
        seen = 0
        total = 0.0
        for rows in _batches(train_index, config.batch_size, generator, True):
            optimizer.zero_grad(set_to_none=True)
            prediction = _forward_batch(
                model, fingerprint, expression, doses, cell_index, compound_index, rows
            )
            target = torch.from_numpy(y[rows])
            loss = criterion(prediction, target)
            if not torch.isfinite(loss):
                raise RuntimeError("Training loss stopped being finite")
            loss.backward()
            for parameter in model.parameters():
                if parameter.grad is not None and not torch.isfinite(parameter.grad).all():
                    raise RuntimeError("Training gradient stopped being finite")
            nn.utils.clip_grad_norm_(model.parameters(), config.gradient_clip)
            optimizer.step()
            total += float(loss.detach()) * int(rows.size)
            seen += int(rows.size)
        score, slice_scores = validation_score(
            model, fingerprint, expression, doses, responses, cell_index,
            compound_index, validation_masks, config.batch_size
        )
        history.append({
            "epoch": epoch + 1,
            "train_loss": total / seen,
            "validation_mae": score,
            "slices": slice_scores,
        })
        print(
            f"seed {seed} {loss_name} epoch {epoch + 1} "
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
    return {"best_validation_mae": best_score, "history": history, "loss": loss_name, "seed": int(seed)}


def math_inf():
    return float("inf")


@torch.no_grad()
def predict_indices(model, fingerprint, expression, doses, cell_index, compound_index,
                    indices, batch_size):
    model.eval()
    indices = np.asarray(indices, dtype=np.int64)
    predicted = np.empty(indices.size, dtype=np.float64)
    start = 0
    for rows in _batches(indices, batch_size, None, False):
        prediction = _forward_batch(
            model, fingerprint, expression, doses, cell_index, compound_index, rows
        )
        predicted[start:start + rows.size] = prediction.detach().cpu().numpy()
        start += rows.size
    return predicted


def validation_score(model, fingerprint, expression, doses, responses, cell_index,
                     compound_index, validation_masks, batch_size):
    scores = {}
    for name in ("val_scaffold", "val_donor", "val_both"):
        indices = np.flatnonzero(validation_masks[name])
        if indices.size == 0:
            raise AssertionError(f"Validation slice {name} is empty")
        predicted = predict_indices(
            model, fingerprint, expression, doses, cell_index, compound_index,
            indices, batch_size,
        )
        scores[name] = float(np.mean(np.abs(predicted - responses[indices])))
    return float(np.mean(list(scores.values()))), scores


def regression_metrics(y, predicted):
    y = np.asarray(y, dtype=np.float64)
    predicted = np.asarray(predicted, dtype=np.float64)
    if y.shape != predicted.shape or y.size == 0:
        raise ValueError("Metrics need a nonempty aligned prediction")
    error = predicted - y
    return {
        "n": int(y.size),
        "mae": float(np.mean(np.abs(error))),
        "rmse": float(np.sqrt(np.mean(np.square(error)))),
        "prediction_std": float(np.std(predicted)),
        "residual_std": float(np.std(error)),
    }


def score_aligned(predictions, y):
    """Score every model on the rows where all of them are finite."""
    y = np.asarray(y, dtype=np.float64)
    finite = np.isfinite(y)
    for predicted in predictions.values():
        if len(predicted) != y.shape[0]:
            raise AssertionError("Models were scored on different rows")
        finite &= np.isfinite(predicted)
    if not np.any(finite):
        raise AssertionError("Models have no shared finite rows")
    scored = {}
    for name, predicted in predictions.items():
        scored[name] = regression_metrics(y[finite], np.asarray(predicted)[finite])
    return {"n_rows": int(y.size), "n_compared": int(finite.sum()), "models": scored}


def compound_cell_effects(y, predicted, compound_index, cell_index, codes, mask, details=False):
    """Macro-average cell-effect error across compounds, not across cell pairs."""
    chosen = np.flatnonzero(mask & (codes >= 0) & (codes < 8))
    if chosen.size == 0:
        return {"n_compounds": 0, "cell_effect_mae": None, "macro_response_mae": None}
    compound = compound_index[chosen]
    dose = codes[chosen]
    cell = cell_index[chosen]
    order = np.lexsort((cell, dose, compound))
    chosen = chosen[order]
    compound = compound[order]
    dose = dose[order]
    cell = cell[order]
    change = np.flatnonzero((np.diff(compound) != 0) | (np.diff(dose) != 0)) + 1
    starts = np.r_[0, change]
    ends = np.r_[change, chosen.size]
    per_compound = {}
    for start, end in zip(starts, ends):
        block = chosen[start:end]
        cells = cell[start:end]
        _, unique_index = np.unique(cells, return_index=True)
        # Average duplicate plate rows inside each cell before comparing cells.
        observed = []
        expected = []
        for cell_id in cells[np.sort(unique_index)]:
            take = block[cells == cell_id]
            if not np.all(np.isfinite(predicted[take])) or not np.all(np.isfinite(y[take])):
                continue
            observed.append(float(np.mean(y[take])))
            expected.append(float(np.mean(predicted[take])))
        if len(observed) < 2:
            continue
        observed = np.asarray(observed, dtype=np.float64)
        expected = np.asarray(expected, dtype=np.float64)
        effect_error = np.abs((observed - observed.mean()) - (expected - expected.mean()))
        response_error = np.abs(observed - expected)
        bucket = per_compound.setdefault(int(compound[start]), [])
        bucket.append((float(effect_error.mean()), float(response_error.mean())))
    if not per_compound:
        return {"n_compounds": 0, "cell_effect_mae": None, "macro_response_mae": None}
    compound_ids = sorted(per_compound)
    effect = [np.mean([item[0] for item in per_compound[item]]) for item in compound_ids]
    response = [np.mean([item[1] for item in per_compound[item]]) for item in compound_ids]
    result = {
        "n_compounds": len(per_compound),
        "cell_effect_mae": float(np.mean(effect)),
        "macro_response_mae": float(np.mean(response)),
    }
    if details:
        result["compound_ids"] = [int(item) for item in compound_ids]
        result["cell_effect_per_compound"] = [float(item) for item in effect]
    return result


def drug_dependent_difference(y, predicted, compound_index, cell_index, codes, mask, dose_code=0):
    """Spread of one cell pair's predicted difference across compounds at one dose."""
    chosen = np.flatnonzero(mask & (codes == dose_code))
    if chosen.size == 0:
        return {"n_compounds": 0, "predicted_difference_std": None, "observed_difference_std": None}
    cells, counts = np.unique(cell_index[chosen], return_counts=True)
    if cells.size < 2:
        return {"n_compounds": 0, "predicted_difference_std": None, "observed_difference_std": None}
    order = np.argsort(-counts, kind="mergesort")
    cell_a = int(cells[order[0]])
    cell_b = int(cells[order[1]])
    by_compound = {}
    for row in chosen:
        key = int(compound_index[row])
        slot = by_compound.setdefault(key, {})
        cell_id = int(cell_index[row])
        if cell_id != cell_a and cell_id != cell_b:
            continue
        if not np.isfinite(predicted[row]):
            continue
        values = slot.setdefault(cell_id, [])
        values.append((float(y[row]), float(predicted[row])))
    observed = []
    expected = []
    for slot in by_compound.values():
        if cell_a not in slot or cell_b not in slot:
            continue
        observed.append(np.mean([item[0] for item in slot[cell_a]]) - np.mean([item[0] for item in slot[cell_b]]))
        expected.append(np.mean([item[1] for item in slot[cell_a]]) - np.mean([item[1] for item in slot[cell_b]]))
    if len(expected) < 2:
        return {"n_compounds": len(expected), "predicted_difference_std": None, "observed_difference_std": None}
    return {
        "n_compounds": len(expected),
        "cell_a": cell_a,
        "cell_b": cell_b,
        "predicted_difference_std": float(np.std(expected)),
        "observed_difference_std": float(np.std(observed)),
    }


def build_model(config, n_genes, seed, use_interactions=True):
    _seed(seed)
    return InteractionNet(
        config.n_bits, n_genes, config.drug_dim, config.cell_dim, config.dose_dim,
        config.inter_dim, config.hidden, config.dropout, use_interactions,
    )


def select_loss(fingerprint, expression, doses, responses, cell_index, compound_index,
                train_index, masks, config):
    """Pick mse or huber using development validation. Ties keep the robust loss."""
    results = []
    for loss_name in config.losses:
        model = build_model(config, expression.shape[1], config.seed, True)
        trained = train_network(
            model, fingerprint, expression, doses, responses, cell_index, compound_index,
            train_index, masks, config, config.seed, loss_name, config.select_epochs,
            patience=1,
        )
        results.append(trained)
    results.sort(key=lambda item: (item["best_validation_mae"], 0 if item["loss"] == "huber" else 1))
    return results[0]["loss"], results


def fit_baselines(cell_matrix, gene_ids, fingerprint, doses, responses, cell_index,
                  compound_index, train_positions, train_index, config):
    """Refit the existing median and additive linear models on the training rows."""
    preprocessor = response_model.ExpressionPreprocessor.fit(
        cell_matrix[train_positions], config.baseline_gene_keep, config.baseline_components
    )
    scores = preprocessor.transform(cell_matrix)
    train_index = np.asarray(train_index, dtype=np.int64)
    codes = response_model.dose_codes(doses)
    medians, counts = response_model.fit_dose_median(codes[train_index], responses[train_index])
    dose_model = response_model.DoseMedianModel(medians, counts, 0.0, 30)

    def raw_structure(rows):
        log_dose = np.log10(doses[rows])[:, None]
        return np.concatenate([fingerprint[compound_index[rows]].astype(np.float64), log_dose], axis=1)

    def raw_expression(rows):
        log_dose = np.log10(doses[rows])[:, None]
        return np.concatenate([
            fingerprint[compound_index[rows]].astype(np.float64),
            log_dose,
            scores[cell_index[rows]],
        ], axis=1)

    structure_coef, structure_mean, structure_std = response_model.fit_linear(
        raw_structure, train_index, responses, config.baseline_alpha, 8192
    )
    expression_coef, expression_mean, expression_std = response_model.fit_linear(
        raw_expression, train_index, responses, config.baseline_alpha, 8192
    )
    return {
        "preprocessor": preprocessor,
        "gene_ids": [gene_ids[int(index)] for index in preprocessor.gene_index],
        "dose": dose_model,
        "codes": codes,
        "structure": response_model.LinearModel(structure_coef, structure_mean, structure_std, 0.0, False),
        "expression": response_model.LinearModel(
            expression_coef, expression_mean, expression_std, 0.0, True
        ),
        "raw_structure": raw_structure,
        "raw_expression": raw_expression,
    }


def predict_baselines(baselines, indices, chunk=8192):
    """Predict in chunks so a full slice is not one dense feature matrix."""
    indices = np.asarray(indices, dtype=np.int64)
    dose_prediction, _abstain = baselines["dose"].predict(baselines["codes"][indices])
    structure = np.empty(indices.size, dtype=np.float64)
    expression = np.empty(indices.size, dtype=np.float64)
    for start in range(0, indices.size, int(chunk)):
        block = indices[start:start + int(chunk)]
        stop = start + block.size
        structure[start:stop] = baselines["structure"].predict_raw(baselines["raw_structure"](block))
        expression[start:stop] = baselines["expression"].predict_raw(baselines["raw_expression"](block))
    return {
        "dose_median": np.asarray(dose_prediction, dtype=np.float64),
        "structure": structure,
        "structure_expression": expression,
    }


def compound_dose_reference(frame, partition):
    """Training compound-and-dose median, with the dose median as fallback.

    This diagnostic is not a training loss, an early-stopping signal, or a
    model-selection score. It asks whether a seen compound's training median
    already explains a slice.
    """
    responses = np.asarray(frame["responses"], dtype=np.float64)
    compound = np.asarray(frame["compound_index"], dtype=np.int64)
    codes = response_model.dose_codes(frame["doses"])
    train = partition["masks"]["train"]
    usable = (codes >= 0) & (codes < 8)
    on = train & usable
    key = compound[on] * 8 + codes[on]
    order = np.argsort(key, kind="mergesort")
    key = key[order]
    values = responses[on][order]
    if key.size == 0:
        change = np.array([], dtype=np.int64)
    else:
        change = np.flatnonzero(key[1:] != key[:-1]) + 1
    starts = np.r_[0, change]
    ends = np.r_[change, key.size]
    table = np.full((len(frame["scaffolds"]), 8), np.nan, dtype=np.float64)
    for start, end in zip(starts, ends):
        table[int(key[start] // 8), int(key[start] % 8)] = float(np.median(values[start:end]))
    dose_medians, _counts = response_model.fit_dose_median(codes[train], responses[train])
    dose_table = np.full(8, np.nan, dtype=np.float64)
    for code, value in dose_medians.items():
        if 0 <= int(code) < 8:
            dose_table[int(code)] = value
    seen_compound = np.zeros(len(frame["scaffolds"]), dtype=bool)
    if np.any(train):
        seen_compound[np.unique(compound[train])] = True
    reports = {}
    for name, mask in partition["masks"].items():
        if name == "train" or str(name).startswith("exploratory"):
            continue
        rows = np.flatnonzero(mask & usable)
        specific = table[compound[rows], codes[rows]]
        predicted = np.where(np.isfinite(specific), specific, dose_table[codes[rows]])
        seen = seen_compound[compound[rows]]
        finite = np.isfinite(predicted) & np.isfinite(responses[rows])
        def _metrics(selector):
            if not np.any(selector):
                return None
            return regression_metrics(responses[rows][selector], predicted[selector])
        reports[name] = {
            "role": "post_hoc_diagnostic_not_used_for_selection",
            "rows": _metrics(finite),
            "rows_with_training_compound": _metrics(finite & seen),
            "rows_without_training_compound": _metrics(finite & ~seen),
            "fraction_rows_with_training_compound": float(np.mean(seen)) if seen.size else None,
        }
    return reports


def slice_report(predictions, y, compound_index, cell_index, codes, mask):
    indices = np.flatnonzero(mask)
    for name, predicted in predictions.items():
        if len(predicted) != indices.size:
            raise AssertionError(f"{name} predictions do not match the evaluation rows")
    aligned = {name: predicted for name, predicted in predictions.items()}
    compared = score_aligned(
        {name: value for name, value in aligned.items()},
        y[indices],
    )
    effects = {}
    dependence = {}
    for name, predicted in aligned.items():
        effects[name] = compound_cell_effects(
            y[indices], predicted, compound_index[indices], cell_index[indices],
            codes[indices], np.ones(indices.size, dtype=bool),
        )
        dependence[name] = drug_dependent_difference(
            y[indices], predicted, compound_index[indices], cell_index[indices],
            codes[indices], np.ones(indices.size, dtype=bool),
        )
    return {"rows": compared, "cell_effects": effects, "drug_dependence_at_10uM": dependence}


def load_frame(config, warehouse=None, artifact_root=None, catalog_dir=None):
    """Load eligible HTS002 rows. Expression stays one vector per cell line.

    The cache is reused only when the fingerprint settings, warehouse, catalog
    hash, source record, and frame schema all match. A mismatch rebuilds the
    frame in ``artifact_root`` instead of pairing old fingerprints with new
    settings.
    """
    warehouse = Path(warehouse or response_model.prism_loader.DEFAULT_WAREHOUSE)
    root = Path(artifact_root) if artifact_root is not None else ARTIFACT_ROOT
    cache = root / "eligible_frame.npz"
    meta_path = root / "eligible_frame.json"
    source = _source_record()
    identity = cache_identity(config, warehouse, catalog_dir)
    if cache.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        with np.load(cache, allow_pickle=False) as arrays:
            width = int(arrays["fingerprints"].shape[1]) if "fingerprints" in arrays.files else -1
            current = cache_is_current(meta, identity, width)
            if current:
                labels = meta["labels"]
                match = meta["match"]
                loaded = _frame_from_parts(arrays, labels, match, source)
        if current:
            print("Loaded cached eligible HTS002 frame", file=sys.stderr)
            return loaded
        print(
            "Eligible-frame cache does not match fingerprint settings or provenance; rebuilding",
            file=sys.stderr,
        )
    print("Building eligible HTS002 frame from the verified warehouse", file=sys.stderr)
    feature_config = response_model.Config(n_bits=config.n_bits, radius=config.radius)
    expression_ids, genes, expression = response_model.load_expression()
    library, _rejected = response_model._secondary_library(warehouse, feature_config)
    catalog = response_model.load_catalog(catalog_dir) if catalog_dir is not None else response_model.load_catalog()
    secondary = response_model.load_secondary(warehouse, expression_ids, library, catalog)
    index = {label: position for position, label in enumerate(expression_ids)}
    missing = [label for label in secondary["cell_labels"] if label not in index]
    if missing:
        raise ValueError("Eligible cell lines are missing pretreatment expression")
    rows = np.asarray([index[label] for label in secondary["cell_labels"]], dtype=np.int64)
    cell_matrix = np.asarray(expression[rows], dtype=np.float32)
    if int(secondary["fingerprints"].shape[1]) != int(config.n_bits):
        raise ValueError("Parsed fingerprints do not match the requested length")
    root.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        cache,
        cell_index=np.asarray(secondary["cell_index"], dtype=np.int32),
        compound_index=np.asarray(secondary["compound_index"], dtype=np.int32),
        doses=np.asarray(secondary["doses"], dtype=np.float64),
        responses=np.asarray(secondary["responses"], dtype=np.float64),
        fingerprints=np.asarray(secondary["fingerprints"], dtype=np.float32),
        cell_matrix=cell_matrix,
    )
    labels = {
        "cell_labels": list(secondary["cell_labels"]),
        "compound_labels": list(secondary["compound_labels"]),
        "donor_groups": list(secondary["donor_groups"]),
        "scaffolds": list(secondary["scaffolds"]),
        "gene_ids": list(genes),
    }
    meta_path.write_text(json.dumps({
        "identity": identity,
        "sources": source,
        "labels": labels,
        "match": _jsonable(secondary["match"]),
    }), encoding="utf-8")
    arrays = np.load(cache, allow_pickle=False)
    return _frame_from_parts(arrays, labels, secondary["match"], source)


def _frame_from_parts(arrays, labels, match, source):
    match = dict(match)
    if match.get("n_expression_genes") is None:
        match["n_expression_genes"] = len(labels["gene_ids"])
    return {
        "cell_index": np.asarray(arrays["cell_index"], dtype=np.int64),
        "compound_index": np.asarray(arrays["compound_index"], dtype=np.int64),
        "doses": np.asarray(arrays["doses"], dtype=np.float64),
        "responses": np.asarray(arrays["responses"], dtype=np.float64),
        "fingerprints": np.asarray(arrays["fingerprints"], dtype=np.float32),
        "cell_matrix": np.asarray(arrays["cell_matrix"], dtype=np.float32),
        "gene_ids": list(labels["gene_ids"]),
        "cell_labels": list(labels["cell_labels"]),
        "compound_labels": list(labels["compound_labels"]),
        "donor_groups": list(labels["donor_groups"]),
        "scaffolds": list(labels["scaffolds"]),
        "match": match,
        "sources": source,
    }


def featurization_settings(config):
    """Settings that define the cached fingerprints. A change must miss the cache."""
    return {
        "type": "morgan",
        "radius": int(config.radius),
        "n_bits": int(config.n_bits),
        "include_chirality": bool(MORGAN_INCLUDE_CHIRALITY),
        "generator": "rdkit.Chem.rdFingerprintGenerator.GetMorganGenerator",
    }


def catalog_provenance(catalog_dir=None):
    catalog_dir = Path(catalog_dir or response_model.CATALOG_DIR)
    path = catalog_dir / "QHL_Cell_Model_Coverage.csv"
    return {
        "checkpoint_id": response_model.CHECKPOINT_ID,
        "file": path.name,
        "sha256": sha256_file(path),
        "size": path.stat().st_size,
    }


def cache_identity(config, warehouse, catalog_dir=None):
    warehouse = Path(warehouse or response_model.prism_loader.DEFAULT_WAREHOUSE)
    return {
        "frame_cache_schema": FRAME_CACHE_SCHEMA,
        "featurization": featurization_settings(config),
        "warehouse": str(warehouse.resolve()),
        "catalog": catalog_provenance(catalog_dir),
        "sources": _source_record(),
        "preprocessing": {
            "expression": "raw pretreatment log2(TPM+1); no gene filter in the frame",
            "missing_responses": "excluded before the frame; never stored as zero",
            "fingerprint_dtype": "float32",
        },
    }


def cache_is_current(meta, identity, fingerprint_width):
    """Reject a cache whose fingerprints or provenance do not match the request."""
    if not isinstance(meta, dict) or meta.get("identity") != identity:
        return False
    try:
        width = int(fingerprint_width)
        requested = int(identity["featurization"]["n_bits"])
    except (KeyError, TypeError, ValueError):
        return False
    return width == requested


def _source_record():
    return {
        "prism_doi": response_model.prism_loader.FIGSHARE_DOI,
        "prism_files": [
            {"name": item["name"], "md5": item["md5"], "size": item["size"]}
            for item in response_model.prism_loader.FILES
        ],
        "expression_doi": response_model.DEPMAP_DOI,
        "expression_file": response_model.DEPMAP_FILE["name"],
        "expression_md5": response_model.DEPMAP_FILE["md5"],
        "expression_transform": "log2(TPM+1) protein-coding genes, pretreatment",
        "assay_id": response_model.SECONDARY_ASSAY,
        "screen": response_model.HTS_SCREEN,
        "response_unit": ENDPOINT,
        "control": response_model.prism_loader.PRISM_CONTROL,
        "concentration_unit": response_model.prism_loader.PRISM_CONCENTRATION_UNIT,
        "exposure_time": None,
        "exposure_time_unit": None,
        "checkpoint_catalog": response_model.CHECKPOINT_ID,
        "liver_assay_excluded": response_model.prism_loader.LIVER_ASSAY_ID,
    }


def prepare_training(frame, config):
    partition = assign_partitions(
        frame["scaffolds"], frame["donor_groups"], frame["cell_index"],
        frame["compound_index"], config,
    )
    assert_split_separation(partition, frame["cell_index"], frame["compound_index"])
    if response_model.SECONDARY_ASSAY == response_model.prism_loader.LIVER_ASSAY_ID:
        raise AssertionError("PRISM labels were mixed with the liver RNA assay")
    train_cells = np.flatnonzero([
        donor in partition["train_donors"] for donor in frame["donor_groups"]
    ])
    schema = fit_gene_schema(
        frame["cell_matrix"], train_cells, frame["gene_ids"], config.gene_keep
    )
    assert_preprocessing_provenance(
        frame["cell_matrix"], train_cells, frame["gene_ids"], config.gene_keep, schema
    )
    expression = schema.transform(frame["cell_matrix"])
    train_index = np.flatnonzero(partition["masks"]["train"])
    if train_index.size < 1000:
        raise AssertionError("Training partition is unexpectedly small")
    return partition, schema, expression, train_cells, train_index


def run_check(config=None, warehouse=None):
    """Small real-data pass: finite gradients, decreasing loss, and reload."""
    config = config or TrainConfig()
    torch.set_num_threads(os.cpu_count() or 1)
    started = time.perf_counter()
    frame = load_frame(config, warehouse)
    _partition, schema, expression, _cells, train_index = prepare_training(frame, config)
    generator = np.random.default_rng(config.seed)
    take = min(int(config.check_rows), int(train_index.size))
    subset = np.sort(generator.choice(train_index, size=take, replace=False))
    model = build_model(config, expression.shape[1], config.seed, True)
    losses = []
    y = frame["responses"].astype(np.float32)
    optimizer = torch.optim.AdamW(model.parameters(), lr=config.learning_rate, weight_decay=config.weight_decay)
    criterion = _loss("huber", config.huber_delta)
    finite_gradient = False
    for _epoch in range(int(config.check_epochs)):
        model.train()
        total = 0.0
        seen = 0
        for rows in _batches(subset, 1024, generator, True):
            optimizer.zero_grad(set_to_none=True)
            prediction = _forward_batch(
                model, frame["fingerprints"], expression, frame["doses"],
                frame["cell_index"], frame["compound_index"], rows,
            )
            loss = criterion(prediction, torch.from_numpy(y[rows]))
            loss.backward()
            finite_gradient = all(
                parameter.grad is None or torch.isfinite(parameter.grad).all()
                for parameter in model.parameters()
            )
            optimizer.step()
            total += float(loss.detach()) * int(rows.size)
            seen += int(rows.size)
        losses.append(total / seen)
    directory = ARTIFACT_ROOT / "check"
    save_checkpoint(directory, model, schema, config, frame, {
        "role": "real_data_check",
        "rows": int(take),
        "losses": losses,
        "hardware": hardware_record(),
        "seconds": time.perf_counter() - started,
        "peak_rss_mib": peak_rss_mib(),
    })
    reloaded = load_predictor(directory)
    probe = subset[:32]
    original = predict_indices(
        model, frame["fingerprints"], expression, frame["doses"],
        frame["cell_index"], frame["compound_index"], probe, 32,
    )
    restored = reloaded.predict_rows(
        frame["fingerprints"][frame["compound_index"][probe]],
        expression[frame["cell_index"][probe]],
        frame["doses"][probe],
    )
    learned = losses[-1] < losses[0]
    matched = bool(np.allclose(original, restored, rtol=1e-5, atol=1e-5))
    report = {
        "role": "real_data_check",
        "compute": "cpu",
        "rows": int(take),
        "losses": losses,
        "loss_decreased": learned,
        "gradients_finite": bool(finite_gradient),
        "reload_matches": matched,
        "seconds": time.perf_counter() - started,
        "peak_rss_mib": peak_rss_mib(),
        "hardware": hardware_record(),
        "checkpoint": str(directory),
    }
    print(json.dumps(report, indent=2))
    if not (learned and finite_gradient and matched):
        raise SystemExit(1)
    return report


def run_pilot(config=None, warehouse=None, output_dir=None):
    """CPU pilot. This is not a full multi-GPU training run."""
    config = config or TrainConfig()
    output_dir = Path(output_dir or (ARTIFACT_ROOT / "pilot"))
    torch.set_num_threads(os.cpu_count() or 1)
    started = time.perf_counter()
    frame = load_frame(config, warehouse)
    partition, schema, expression, train_cells, train_index = prepare_training(frame, config)
    print(
        f"Training rows {train_index.size} genes {len(schema.gene_ids)} "
        f"cpu threads {torch.get_num_threads()}",
        file=sys.stderr,
    )
    baselines = fit_baselines(
        frame["cell_matrix"], frame["gene_ids"], frame["fingerprints"], frame["doses"],
        frame["responses"], frame["cell_index"], frame["compound_index"],
        train_cells, train_index, config,
    )
    chosen_loss, selection = select_loss(
        frame["fingerprints"], expression, frame["doses"], frame["responses"],
        frame["cell_index"], frame["compound_index"], train_index, partition["masks"], config,
    )
    print(f"Selected loss {chosen_loss} on development validation", file=sys.stderr)
    seed_runs = []
    predictions_by_seed = {name: [] for name in (
        "val_scaffold", "val_donor", "val_both",
        "exploratory_scaffold", "exploratory_donor", "exploratory_both",
    )}
    for seed in config.seeds:
        model = build_model(config, expression.shape[1], seed, True)
        trained = train_network(
            model, frame["fingerprints"], expression, frame["doses"], frame["responses"],
            frame["cell_index"], frame["compound_index"], train_index, partition["masks"],
            config, seed, chosen_loss, config.max_epochs, config.patience,
        )
        directory = output_dir / f"seed-{seed}"
        save_checkpoint(directory, model, schema, config, frame, {
            "role": "cpu_pilot",
            "loss": chosen_loss,
            "seed": int(seed),
            "training": trained,
            "train_donors": sorted(partition["train_donors"]),
            "train_scaffolds": sorted(partition["train_scaffolds"]),
        }, partition)
        seed_runs.append({"seed": int(seed), "training": trained, "checkpoint": str(directory)})
        for name, mask in partition["masks"].items():
            if name == "train" or name not in predictions_by_seed:
                continue
            indices = np.flatnonzero(mask)
            predictions_by_seed[name].append(predict_indices(
                model, frame["fingerprints"], expression, frame["doses"],
                frame["cell_index"], frame["compound_index"], indices, config.batch_size,
            ))
    validation = {}
    exploratory = {}
    for name, mask in partition["masks"].items():
        if name == "train":
            continue
        indices = np.flatnonzero(mask)
        baseline_predictions = predict_baselines(baselines, indices)
        neural_stack = np.vstack(predictions_by_seed[name])
        neural_mean = neural_stack.mean(axis=0)
        per_seed = [
            regression_metrics(frame["responses"][indices], neural_stack[offset])
            for offset in range(neural_stack.shape[0])
        ]
        predictions = dict(baseline_predictions)
        predictions["interaction_network_mean"] = neural_mean
        block = slice_report(
            predictions, frame["responses"], frame["compound_index"], frame["cell_index"],
            baselines["codes"], mask,
        )
        block["interaction_network_per_seed"] = per_seed
        block["prediction_variability_across_seeds"] = float(np.std(neural_stack, axis=0).mean())
        if name.startswith("exploratory"):
            block["exploratory"] = True
            block["note"] = (
                "These slices match the previously inspected frozen holdout. "
                "They were not used to train, stop, or select the loss. "
                "A reshuffle of this holdout is not independent confirmation."
            )
            exploratory[name] = block
        else:
            validation[name] = block
    payload = {
        "model_version": MODEL_VERSION,
        "compute": "cpu_pilot",
        "not_a_full_training_run": True,
        "hardware": hardware_record(),
        "seconds": time.perf_counter() - started,
        "peak_rss_mib": peak_rss_mib(),
        "endpoint": ENDPOINT,
        "exposure_time": None,
        "selected_loss": chosen_loss,
        "loss_selection": [
            {"loss": item["loss"], "best_validation_mae": item["best_validation_mae"]}
            for item in selection
        ],
        "seeds": list(config.seeds),
        "seed_runs": seed_runs,
        "config": config.as_dict(),
        "match": _jsonable(frame["match"]),
        "n_train_rows": int(train_index.size),
        "n_train_cells": int(train_cells.size),
        "n_train_scaffolds": len(partition["train_scaffolds"]),
        "n_val_scaffolds": len(partition["val_scaffolds"]),
        "n_train_donors": len(partition["train_donors"]),
        "n_val_donors": len(partition["val_donors"]),
        "n_genes": len(schema.gene_ids),
        "sources": frame["sources"],
        "validation": validation,
        "exploratory_previously_inspected_holdout": exploratory,
        "inference_checkpoint": str(output_dir / f"seed-{config.seeds[0]}"),
        "inference_seed_rule": "first pre-specified seed, not the lower error",
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "metrics.json").write_text(json.dumps(_jsonable(payload), indent=2), encoding="utf-8")
    (output_dir / "split_manifest.json").write_text(json.dumps({
        "train_scaffolds": sorted(partition["train_scaffolds"]),
        "val_scaffolds": sorted(partition["val_scaffolds"]),
        "frozen_test_scaffolds": sorted(partition["frozen_test_scaffolds"]),
        "train_donors": sorted(partition["train_donors"]),
        "val_donors": sorted(partition["val_donors"]),
        "frozen_test_donors": sorted(partition["frozen_test_donors"]),
    }), encoding="utf-8")
    text = format_pilot_report(payload)
    sys.stdout.write(text)
    return payload


def format_pilot_report(payload):
    lines = [
        f"{payload['model_version']} CPU pilot. This is not a full training run.",
        f"Endpoint: {payload['endpoint']}. Exposure time: unknown.",
        f"Hardware: {payload['hardware']['platform']}  cpus={payload['hardware']['cpus']}  gpu={payload['hardware']['gpu']}",
        f"Seconds: {payload['seconds']:.1f}  peak RSS MiB: {payload['peak_rss_mib']:.1f}",
        f"Training rows: {payload['n_train_rows']}  genes: {payload['n_genes']}  loss: {payload['selected_loss']}",
        f"Seeds: {payload['seeds']}  inference uses seed {payload['seeds'][0]}",
        "Development validation. Each compound counts once in the cell-effect summary.",
        "",
    ]
    for name, block in payload["validation"].items():
        lines.append(name)
        lines.extend(_model_lines(block))
        lines.append("")
    lines.append("Exploratory score of the previously inspected frozen holdout.")
    lines.append("Not used for training, early stopping, or loss selection.")
    for name, block in payload["exploratory_previously_inspected_holdout"].items():
        lines.append(name)
        lines.extend(_model_lines(block))
        lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _model_lines(block):
    lines = []
    for name, metrics in block["rows"]["models"].items():
        effect = block["cell_effects"][name]
        dependence = block["drug_dependence_at_10uM"][name]
        lines.append(
            f"  {name}: n={metrics['n']} MAE={metrics['mae']:.4f} RMSE={metrics['rmse']:.4f} "
            f"prediction_std={metrics['prediction_std']:.4f} "
            f"cell_effect_mae={_num(effect['cell_effect_mae'])} "
            f"compounds={effect['n_compounds']} "
            f"drug_difference_std={_num(dependence['predicted_difference_std'])}"
        )
    if "prediction_variability_across_seeds" in block:
        lines.append(
            f"  across_seed_prediction_std={block['prediction_variability_across_seeds']:.4f}"
        )
    return lines


def _num(value):
    if value is None:
        return "na"
    return f"{value:.4f}"


def hardware_record():
    return {
        "platform": platform.platform(),
        "cpus": os.cpu_count(),
        "gpu": torch.cuda.is_available(),
        "torch": torch.__version__,
        "compute": "cpu",
    }


def peak_rss_mib():
    status = Path("/proc/self/status").read_text(encoding="utf-8")
    for line in status.splitlines():
        if line.startswith("VmHWM:"):
            return float(line.split()[1]) / 1024.0
    return None


def save_checkpoint(directory, model, schema, config, frame, extra, partition=None,
                    expression_mode="observed"):
    if expression_mode not in ("observed", "constant_training_mean"):
        raise ValueError("Unsupported expression mode")
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    state_path = directory / "state.pt"
    torch.save(model.state_dict(), state_path)
    digest = sha256_file(state_path)
    train_donors = set(extra.get("train_donors") or [])
    if partition is not None:
        train_donors = set(partition["train_donors"])
    train_scaffolds = set(partition["train_scaffolds"]) if partition is not None else set()
    compound_train = np.asarray([
        scaffold in train_scaffolds for scaffold in frame["scaffolds"]
    ], dtype=bool)
    if not np.any(compound_train):
        compound_train = np.ones(len(frame["scaffolds"]), dtype=bool)
    if int(np.asarray(frame["fingerprints"]).shape[1]) != int(config.n_bits):
        raise ValueError("Fingerprint width does not match the checkpoint settings")
    cell_expression = schema.transform(frame["cell_matrix"])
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
    arrays_digest = sha256_file(array_path)
    doses = np.asarray(frame["doses"], dtype=np.float64)
    train_rows = partition["masks"]["train"] if partition is not None else np.ones(doses.shape[0], dtype=bool)
    metadata = {
        "model_version": MODEL_VERSION,
        "endpoint": ENDPOINT,
        "exposure_time": None,
        "exposure_time_unit": None,
        "dose_unit": "uM",
        "dose_training_min_uM": float(np.min(doses[train_rows])),
        "dose_training_max_uM": float(np.max(doses[train_rows])),
        "nominal_doses_uM": list(response_model.NOMINAL_DOSES),
        "architecture": {
            "family": "interaction_net",
            "n_bits": config.n_bits,
            "n_genes": len(schema.gene_ids),
            "drug_dim": config.drug_dim,
            "cell_dim": config.cell_dim,
            "dose_dim": config.dose_dim,
            "inter_dim": config.inter_dim,
            "hidden": config.hidden,
            "dropout": config.dropout,
            "use_interactions": True,
        },
        "expression_mode": expression_mode,
        "featurization": featurization_settings(config),
        "gene_ids": list(schema.gene_ids),
        "gene_namespace": GENE_NAMESPACE,
        "cell_labels": list(frame["cell_labels"]),
        "cell_donors": list(frame["donor_groups"]),
        "cell_in_training": [donor in train_donors for donor in frame["donor_groups"]],
        "state_sha256": digest,
        "arrays_sha256": arrays_digest,
        "sources": frame["sources"],
        "tanimoto_flag": config.tanimoto_flag,
        "patient_response_inference": False,
        "confidence_intervals": False,
        "extra": _jsonable(extra),
    }
    (directory / "checkpoint.json").write_text(json.dumps(metadata), encoding="utf-8")
    (directory / "state.pt.sha256").write_text(digest + "\n", encoding="utf-8")
    write_inference_manifest(directory)
    return directory


def write_inference_manifest(directory):
    """Hash every file required to reproduce an inference call."""
    directory = Path(directory)
    files = {
        name: sha256_file(directory / name)
        for name in INFERENCE_MANIFEST_FILES
    }
    manifest = {"schema_version": 1, "files": files}
    (directory / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def verify_inference_manifest(directory):
    """Reject a checkpoint whose arrays, state, or metadata were swapped."""
    directory = Path(directory)
    manifest_path = directory / "manifest.json"
    if not manifest_path.exists():
        raise ValueError("checkpoint")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = manifest.get("files")
    if not isinstance(files, dict) or set(files) != set(INFERENCE_MANIFEST_FILES):
        raise ValueError("checkpoint")
    for name, digest in files.items():
        if not isinstance(digest, str) or sha256_file(directory / name) != digest:
            raise ValueError("checkpoint")
    metadata = json.loads((directory / "checkpoint.json").read_text(encoding="utf-8"))
    if metadata.get("state_sha256") != files["state.pt"]:
        raise ValueError("checkpoint")
    if metadata.get("arrays_sha256") != files["arrays.npz"]:
        raise ValueError("checkpoint")
    return metadata


def assert_checkpoint_arrays(metadata, arrays):
    """Array shapes have to match the gene list and fingerprint settings."""
    architecture = metadata["architecture"]
    expression = np.asarray(arrays["cell_expression"])
    fingerprints = np.asarray(arrays["train_fingerprints"])
    gene_ids = list(metadata["gene_ids"])
    if expression.ndim != 2 or expression.shape[0] != len(metadata["cell_labels"]):
        raise ValueError("checkpoint")
    if expression.shape[1] != len(gene_ids) or expression.shape[1] != int(architecture["n_genes"]):
        raise ValueError("checkpoint")
    if fingerprints.ndim != 2 or fingerprints.shape[1] != int(architecture["n_bits"]):
        raise ValueError("checkpoint")
    if len(metadata["cell_in_training"]) != len(metadata["cell_labels"]):
        raise ValueError("checkpoint")


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


class Predictor:
    """Reload a checkpoint without executing stored code."""

    def __init__(self, model, metadata, cell_expression, train_fingerprints):
        self.model = model
        self.metadata = metadata
        self.cell_expression = cell_expression
        self.train_fingerprints = train_fingerprints
        self._cells = {
            label: index for index, label in enumerate(metadata["cell_labels"])
        }

    def predict_rows(self, fingerprint, expression, doses):
        self.model.eval()
        fingerprint = np.asarray(fingerprint, dtype=np.float32)
        expression = np.asarray(expression, dtype=np.float32)
        doses = np.asarray(doses, dtype=np.float64)
        if fingerprint.shape[0] != expression.shape[0] or fingerprint.shape[0] != doses.shape[0]:
            raise ValueError("rows")
        with torch.no_grad():
            prediction = self.model(
                torch.from_numpy(fingerprint),
                torch.from_numpy(expression),
                torch.from_numpy(np.log10(doses).astype(np.float32)[:, None]),
            )
        return prediction.detach().cpu().numpy()

    def predict_catalog_cell(self, depmap_id, parsed_structure, doses):
        if depmap_id not in self._cells:
            raise ValueError("cell")
        position = self._cells[depmap_id]
        doses = np.asarray(doses, dtype=np.float64)
        if doses.ndim != 1 or doses.size == 0 or not np.all(np.isfinite(doses) & (doses > 0)):
            raise ValueError("dose")
        fingerprint = np.repeat(parsed_structure["fingerprint"].astype(np.float32)[None, :], doses.size, axis=0)
        expression = np.repeat(self.cell_expression[position:position + 1], doses.size, axis=0)
        predicted = self.predict_rows(fingerprint, expression, doses)
        similarity = float(response_model.max_tanimoto(
            parsed_structure["fingerprint"].astype(np.float64).reshape(1, -1),
            self.train_fingerprints.astype(np.float64),
        )[0])
        flags = []
        if similarity < float(self.metadata["tanimoto_flag"]):
            flags.append("unfamiliar_chemistry")
        if not self.metadata["cell_in_training"][position]:
            flags.append("unfamiliar_cellular_context")
        dose_flags = [not _dose_supported(dose, self.metadata) for dose in doses]
        if any(dose_flags):
            flags.append("unsupported_dose")
        return {
            "model_version": self.metadata["model_version"],
            "endpoint": self.metadata["endpoint"],
            "exposure_time": None,
            "dose_unit": "uM",
            "cell_id": depmap_id,
            "input_checks": {
                "single_parsed_structure": True,
                "catalog_cell": True,
                "pretreatment_expression": True,
            },
            "max_tanimoto_to_training_chemistry": similarity,
            "similarity_is_not_a_confidence": True,
            "confidence_interval": None,
            "patient_response_inference": False,
            "flags": flags,
            "predictions": [
                {
                    "concentration_uM": float(dose),
                    "log2_fold_change_vs_dmso": float(value),
                    "unsupported_dose": bool(flag),
                }
                for dose, value, flag in zip(doses, predicted, dose_flags)
            ],
        }


def _dose_supported(dose, metadata):
    logs = np.log10(np.asarray(metadata["nominal_doses_uM"], dtype=np.float64))
    if np.min(np.abs(logs - np.log10(dose))) > np.log10(2.0):
        return False
    low = float(metadata["dose_training_min_uM"])
    high = float(metadata["dose_training_max_uM"])
    return low / 2.0 <= float(dose) <= high * 2.0


def load_predictor(directory):
    directory = Path(directory)
    metadata_path = directory / "checkpoint.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    family = metadata.get("architecture", {}).get("family", "interaction_net")
    if family != "interaction_net":
        raise ValueError("checkpoint")
    if (directory / "manifest.json").exists() or "arrays_sha256" in metadata:
        metadata = verify_inference_manifest(directory)
    else:
        digest = sha256_file(directory / "state.pt")
        if digest != metadata.get("state_sha256"):
            raise ValueError("checkpoint")
    arrays = np.load(directory / "arrays.npz", allow_pickle=False)
    assert_checkpoint_arrays(metadata, arrays)
    architecture = metadata["architecture"]
    model = InteractionNet(
        architecture["n_bits"], architecture["n_genes"], architecture["drug_dim"],
        architecture["cell_dim"], architecture["dose_dim"], architecture["inter_dim"],
        architecture["hidden"], architecture["dropout"], architecture["use_interactions"],
    )
    state = torch.load(directory / "state.pt", map_location="cpu", weights_only=True)
    model.load_state_dict(state)
    model.eval()
    cell_expression = np.asarray(arrays["cell_expression"], dtype=np.float32)
    if metadata.get("expression_mode") == "constant_training_mean":
        cell_expression = np.zeros_like(cell_expression)
    return Predictor(
        model, metadata, cell_expression,
        np.asarray(arrays["train_fingerprints"], dtype=np.float32),
    )


def sdf_records(text):
    """Return every SDF record, including records that will fail to parse."""
    return [chunk for chunk in str(text).split("$$$$") if chunk.strip()]


def read_structure(path, n_bits, radius):
    path = Path(path)
    try:
        if path.suffix.lower() == ".sdf":
            records = sdf_records(path.read_text(encoding="utf-8", errors="replace"))
            if len(records) != 1:
                return None
            supplier = Chem.SDMolSupplier(str(path), sanitize=True, removeHs=True)
            molecules = list(supplier)
            if len(molecules) != 1 or molecules[0] is None:
                return None
            smiles = Chem.MolToSmiles(molecules[0], isomericSmiles=True)
        else:
            lines = [
                line.strip() for line in path.read_text(encoding="utf-8").splitlines()
                if line.strip() and not line.strip().startswith("#")
            ]
            if len(lines) != 1:
                return None
            smiles = lines[0]
    except OSError:
        return None
    return response_model.structure_from_smiles(smiles, n_bits, radius)


def validate_profile(expression_path, metadata_path, expected_genes):
    """Check a local expression file. This does not authorize patient inference."""
    expected = tuple(expected_genes)
    if not expected or len(set(expected)) != len(expected):
        raise ValueError("schema")
    metadata = json.loads(Path(metadata_path).read_text(encoding="utf-8"))
    if not isinstance(metadata, dict) or metadata.get("schema_version") != 1:
        raise ValueError("schema")
    if metadata.get("normalization") != "log2(TPM+1)":
        raise ValueError("schema")
    if metadata.get("gene_id_namespace") != GENE_NAMESPACE:
        raise ValueError("schema")
    for field in ("tissue", "disease", "assay"):
        if not isinstance(metadata.get(field), str) or not metadata[field].strip():
            raise ValueError("schema")
    values = {}
    with Path(expression_path).open(newline="", encoding="utf-8") as handle:
        reader = __import__("csv").DictReader(handle)
        if reader.fieldnames != ["gene_id", "value"]:
            raise ValueError("schema")
        for row in reader:
            gene = row.get("gene_id")
            if not isinstance(gene, str) or not gene or gene in values:
                raise ValueError("schema")
            try:
                value = float(row["value"])
            except (TypeError, ValueError):
                raise ValueError("schema") from None
            if not np.isfinite(value) or value < 0:
                raise ValueError("schema")
            values[gene] = value
    missing = [gene for gene in expected if gene not in values]
    if missing:
        raise ValueError("schema")
    aligned = np.asarray([values[gene] for gene in expected], dtype=np.float64)
    if not np.any(aligned > 0):
        raise ValueError("schema")
    return {
        "status": "identifier_alignment_only",
        "genes_aligned": len(expected),
        "biological_compatibility_established": False,
        "patient_prediction_available": False,
        "values": aligned,
    }


def _jsonable(value):
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.floating):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def _reject():
    sys.stderr.write(PUBLIC_REJECTION)
    return 1


def command_predict(args):
    try:
        predictor = load_predictor(args.checkpoint)
        parsed = read_structure(
            args.smiles_file,
            predictor.metadata["architecture"]["n_bits"],
            predictor.metadata["featurization"]["radius"],
        )
        if parsed is None:
            raise ValueError("structure")
        from cell_contrast import select_models
        matches = select_models(response_model.load_catalog(), name=args.cell)
        if len(matches) != 1:
            raise ValueError("cell")
        doses = [float(part) for part in args.doses.split(",") if part.strip()]
        result = predictor.predict_catalog_cell(matches[0]["depmap_id_exact"], parsed, doses)
    except (OSError, ValueError, TypeError, json.JSONDecodeError):
        return _reject()
    sys.stdout.write(json.dumps(result, indent=2) + "\n")
    return 0


def command_intake(args):
    try:
        metadata = json.loads(Path(args.checkpoint, "checkpoint.json").read_text(encoding="utf-8"))
        profile = validate_profile(args.expression, args.metadata, metadata["gene_ids"])
    except (OSError, ValueError, TypeError, json.JSONDecodeError, KeyError):
        return _reject()
    sys.stdout.write(json.dumps({
        "status": profile["status"],
        "genes_aligned": profile["genes_aligned"],
        "biological_compatibility_established": False,
        "patient_prediction_available": False,
    }) + "\n")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    check = commands.add_parser("check", help="small real-data training check")
    check.add_argument("--warehouse", default=str(response_model.prism_loader.DEFAULT_WAREHOUSE))
    pilot = commands.add_parser("pilot", help="labeled CPU pilot on HTS002")
    pilot.add_argument("--warehouse", default=str(response_model.prism_loader.DEFAULT_WAREHOUSE))
    pilot.add_argument("--output", default=str(ARTIFACT_ROOT / "pilot"))
    predict = commands.add_parser("predict", help="research prediction for a catalog cell")
    predict.add_argument("--checkpoint", required=True)
    predict.add_argument("--cell", required=True)
    predict.add_argument("--smiles-file", required=True)
    predict.add_argument("--doses", required=True, help="comma-separated micromolar doses")
    intake = commands.add_parser("intake", help="validate a local expression file without predicting")
    intake.add_argument("--checkpoint", required=True)
    intake.add_argument("--expression", required=True)
    intake.add_argument("--metadata", required=True)
    reference = commands.add_parser(
        "compound-median",
        help="post-hoc training compound-dose median; not used for selection",
    )
    reference.add_argument("--warehouse", default=str(response_model.prism_loader.DEFAULT_WAREHOUSE))
    args = parser.parse_args(argv)
    if args.command == "check":
        run_check(warehouse=args.warehouse)
        return 0
    if args.command == "pilot":
        run_pilot(warehouse=args.warehouse, output_dir=args.output)
        return 0
    if args.command == "predict":
        return command_predict(args)
    if args.command == "intake":
        return command_intake(args)
    if args.command == "compound-median":
        frame = load_frame(TrainConfig(), args.warehouse)
        _partition, _schema, _expression, _cells, _train_index = prepare_training(frame, TrainConfig())
        sys.stdout.write(json.dumps(_jsonable(compound_dose_reference(frame, _partition)), indent=2) + "\n")
        return 0
    return _reject()


if __name__ == "__main__":
    raise SystemExit(main())
