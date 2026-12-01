"""Experimental ridge model with explicit drug x cell x dose interactions.

Inputs are numerical descriptors, not atomistic simulation. Upstream encoders
must be fitted on development samples only. No biological checkpoint is shipped.
"""

import argparse
import json

import numpy as np


class InteractionRegressor:
    """Small descriptor baseline, capped to avoid an unbounded outer product."""

    def __init__(self, alpha=0.01, interactions=True, max_features=2048):
        if not np.isfinite(alpha) or alpha <= 0:
            raise ValueError("alpha must be finite and positive")
        self.alpha = alpha
        self.interactions = interactions
        self.max_features = max_features

    def _features(self, drug, cell, dose_um):
        drug, cell = np.asarray(drug, dtype=float), np.asarray(cell, dtype=float)
        dose = np.asarray(dose_um, dtype=float)
        if drug.ndim != 2 or cell.ndim != 2 or dose.ndim != 1:
            raise ValueError("Expected drug/cell matrices and a dose vector")
        if not len(drug) or len(drug) != len(cell) or len(drug) != len(dose):
            raise ValueError("Inputs must have the same nonzero row count")
        if not drug.shape[1] or not cell.shape[1]:
            raise ValueError("Descriptor matrices must have at least one column")
        if not all(np.isfinite(x).all() for x in (drug, cell, dose)) or np.any(dose <= 0):
            raise ValueError("Descriptors must be finite; doses must be positive and finite")
        dimensions = (drug.shape[1], cell.shape[1])
        if hasattr(self, "dimensions_") and dimensions != self.dimensions_:
            raise ValueError("Descriptor dimensions differ from the fitted schema")
        size = sum(dimensions) + 1
        if self.interactions:
            size += 2 * dimensions[0] * dimensions[1] + sum(dimensions)
        if size > self.max_features:
            raise ValueError("Too many features; use development-fitted compact encoders")
        dose = np.log10(dose)[:, None]
        pieces = [drug, cell, dose]
        if self.interactions:
            cross = (drug[:, :, None] * cell[:, None, :]).reshape(len(drug), -1)
            pieces += [cross, drug * dose, cell * dose, cross * dose]
        features = np.concatenate(pieces, axis=1)
        if not np.isfinite(features).all():
            raise ValueError("Feature arithmetic overflow")
        return features, dimensions

    def fit(self, drug, cell, dose_um, response):
        features, dimensions = self._features(drug, cell, dose_um)
        y = np.asarray(response, dtype=float)
        if y.shape != (len(features),) or not np.isfinite(y).all():
            raise ValueError("Response must be one finite value per row")
        self.mean_ = features.mean(axis=0)
        self.scale_ = features.std(axis=0)
        self.scale_[self.scale_ < 1e-12] = 1
        x = np.column_stack([np.ones(len(features)), (features - self.mean_) / self.scale_])
        penalty = np.eye(x.shape[1]) * self.alpha * len(x)
        penalty[0, 0] = 0
        self.coef_ = np.linalg.solve(x.T @ x + penalty, x.T @ y)
        self.dimensions_ = dimensions
        return self

    def predict(self, drug, cell, dose_um):
        if not hasattr(self, "coef_"):
            raise ValueError("Model must be fitted before prediction")
        features, _ = self._features(drug, cell, dose_um)
        x = np.column_stack([np.ones(len(features)), (features - self.mean_) / self.scale_])
        return x @ self.coef_


def synthetic_demo():
    """Hold out both descriptor identities; exercise representational capacity only.

    The target deliberately follows our feature equation. Low error is therefore
    a software check, not evidence of generalization to real drug responses.
    """
    rng = np.random.default_rng(1904)
    drugs = rng.normal(size=(20, 2))
    cells = rng.normal(size=(20, 2))
    doses = np.array([0.01, 0.1, 1.0, 10.0])

    def rows(ids):
        pairs = np.array([(d, c, k) for d in ids for c in ids for k in range(4)])
        d, c, dose = drugs[pairs[:, 0]], cells[pairs[:, 1]], doses[pairs[:, 2]]
        y = d[:, 0] * c[:, 0] * (1 + 0.3 * np.log10(dose)) + 0.2 * c[:, 1]
        return d, c, dose, y

    train, test = rows(range(15)), rows(range(15, 20))
    results = {}
    for name, enabled in (("additive", False), ("interaction", True)):
        model = InteractionRegressor(alpha=1e-4, interactions=enabled).fit(*train)
        results[name + "_mae"] = float(np.mean(np.abs(model.predict(*test[:3]) - test[3])))
    return {"data": "SYNTHETIC ONLY", "biological_validation": False,
            "patient_prediction_available": False, "train_rows": len(train[3]),
            "held_out_rows": len(test[3]), **results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-demo", action="store_true", required=True)
    parser.parse_args()
    print(json.dumps(synthetic_demo(), indent=2))
