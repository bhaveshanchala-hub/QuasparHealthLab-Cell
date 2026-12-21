"""The challenger ordering from `docs/candidate-ranking-plan.md`, and the comparison it has to win.

The question is the product's: a researcher can test three targets, so does a learned ordering put a
measured positive in those three more often than ordering by predicted binding does?

Everything decidable was decided in the plan and is a constant here — the split, the features, the
budget, the tie rule, the folds, the seeds, the minimum useful effect and what happens on either
side of it. The code's job is to not be where those decisions get made.

Three structural guards, because discipline that lives only in a document does not survive a
deadline:

* `outcomes()` filters to one arm **before** it returns anything, and refuses to hand back the
  sealed arm unless it is asked for that arm by name. The development command cannot see a sealed
  patient's label even by mistake.
* `develop()` never opens the seal, and `score_sealed()` refuses to run unless a frozen artifact
  exists whose hash matches what development produced. Freezing is not a convention here; it is the
  only way to reach the holdout.
* Transforms and the regularization strength are fitted inside each training fold, and the fold
  assignment comes from patient codes, not from anything measured.

Commands:

    python -I src/candidate_ranking.py split                 # the split, and its digest
    python -I src/candidate_ranking.py develop                # fit and compare, out of fold
    python -I src/candidate_ranking.py freeze                 # only if development earned it
    python -I src/candidate_ranking.py score-sealed           # once, and only once
    python -I src/candidate_ranking.py prove                  # the weights are learning, and reproducibly
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from collections import OrderedDict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import improve_dataset as improve  # noqa: E402

PLAN = "helios-candidate-ranking/1"

#: The patient split, from `docs/candidate-ranking-plan.md`. The digest is recorded in the plan and
#: this code must reproduce it; `tests/test_candidate_ranking.py` asserts that it does.
SPLIT_FRACTION = 0.3
SPLIT_DIGEST = "61a0d20448430ea78719a80843b22cdd06239d6ed81c1044e88fa2190b2c5a3b"
DEVELOPMENT = "development"
SEALED = "sealed"

SEED = 20261221
FOLDS = 5
INNER_FOLDS = 4
BUDGET = 3
MIN_EFFECT = 0.05
BOOTSTRAP = 10000

#: feature -> transform. Declared in the plan; nothing is added here.
FEATURES = OrderedDict([
    ("RankEL", "log"),          # mutant peptide, NetMHCpan 4.0 eluted-ligand %Rank
    ("RankEL_wt", "log"),       # its wild-type counterpart
    ("Expression", "log1p"),    # gene-level TPM
    ("rna_af", "raw"),          # variant allele fraction in tumour RNA
    ("rna_total", "log1p"),     # RNA read depth at the variant
    ("VarAlFreq", "raw"),       # DNA variant allele frequency
    ("CelPrev", "raw"),         # cellular prevalence
    ("SelfSim", "raw"),         # similarity of the mutant peptide to self
])
RNA_FEATURES = ("rna_af", "rna_total")
L2_GRID = (0.1, 1.0, 10.0, 100.0)

#: The binding column the comparator orders by. An eluted-ligand percentile rank is not an affinity
#: percentile, not an IC50 in nM and not a presentation percentile. Both sides use this one column.
BINDING = "RankEL"

WORK = os.path.join(".data-cache", "vaccine-benchmark-1", "ranking")
FROZEN = "frozen-challenger.json"


class Refused(improve.Refused):
    pass


# --------------------------------------------------------------------------- the split


def split(rows):
    """patient -> arm, from patient codes and cohort labels only."""
    cohorts = OrderedDict()
    for row in rows:
        cohorts.setdefault(row["cohort"], set()).add(row["Patient"])
    arms = OrderedDict()
    for cohort in sorted(cohorts):
        ordered = sorted(cohorts[cohort],
                         key=lambda p: hashlib.sha256(p.encode()).hexdigest())
        held = math.ceil(SPLIT_FRACTION * len(ordered))
        for index, patient in enumerate(ordered):
            arms[patient] = OrderedDict([
                ("cohort", cohort), ("arm", SEALED if index < held else DEVELOPMENT)])
    return arms


def split_digest(arms):
    blob = "\n".join(sorted("%s\t%s\t%s" % (meta["cohort"], patient, meta["arm"])
                            for patient, meta in arms.items()))
    return hashlib.sha256(blob.encode()).hexdigest()


def check_split(arms):
    found = split_digest(arms)
    if found != SPLIT_DIGEST:
        raise Refused(
            "The patient split does not match the one recorded in the plan (%s, found %s). The "
            "split is not re-derived after the fact; fix the data or the code, not the plan."
            % (SPLIT_DIGEST, found))
    return found


def fold_of(patients):
    """patient -> fold, from patient codes and the recorded seed only."""
    ordered = sorted(patients, key=lambda p: hashlib.sha256(
        ("%s/%d" % (p, SEED)).encode()).hexdigest())
    return OrderedDict((patient, index % FOLDS) for index, patient in enumerate(ordered))


# --------------------------------------------------------------- targets and their one row


def target_key(row):
    """The target part of a row's key, in the same shape `improve.targets` groups by.

    One shape, one definition. Two spellings of this key is how a label join silently returns
    nothing, which is exactly what happened the first time this ran.
    """
    return improve.key(row, improve.TARGET)[1:]


def _rank(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("inf")


def representatives(rows):
    """patient -> target -> the one row every method scores (lowest RankEL, then the tie rule)."""
    for row in rows:
        if BINDING not in row:
            # The screened table spells this column Mut_MHCrank_EL and the feature table spells it
            # RankEL. Without this, the wrong table silently makes every row equally bad and the
            # tie rule alone decides the shortlist, which looks like a working ordering.
            raise Refused(
                "These rows carry no %r column, so nothing here can be ordered by binding. The "
                "feature table spells it %r; the screened table spells it 'Mut_MHCrank_EL'."
                % (BINDING, BINDING))
    grouped = improve.targets(rows)
    out = OrderedDict()
    for patient, found in grouped.items():
        picked = OrderedDict()
        for target, hits in found.items():
            picked[target] = sorted(hits, key=lambda r: (
                _rank(r.get(BINDING)), r.get("Mut_peptide", ""), r.get("Genomic_Position", "")))[0]
        out[patient] = picked
    return out


def design(reps, features=FEATURES):
    """Build the feature matrix, one row per target, in a fixed patient/target order."""
    index, matrix, missing = [], [], []
    for patient in reps:
        for target, row in reps[patient].items():
            values, gaps = [], []
            for name, how in features.items():
                raw = row.get(name, "")
                try:
                    value = float(raw)
                except (TypeError, ValueError):
                    gaps.append(name)
                    values.append(0.0)
                    continue
                if not math.isfinite(value):
                    gaps.append(name)
                    values.append(0.0)
                elif how == "log":
                    values.append(math.log(value) if value > 0 else math.log(1e-4))
                elif how == "log1p":
                    values.append(math.log1p(value) if value >= 0 else math.log1p(0.0))
                else:
                    values.append(value)
            index.append((patient, target))
            matrix.append(values)
            missing.append(gaps)
    return index, np.asarray(matrix, dtype=float), missing


# ------------------------------------------------------------------------------- the model


def _sigmoid(z):
    out = np.empty_like(z)
    positive = z >= 0
    out[positive] = 1.0 / (1.0 + np.exp(-z[positive]))
    exp = np.exp(z[~positive])
    out[~positive] = exp / (1.0 + exp)
    return out


def fit(x, y, l2, steps=60, tol=1e-10):
    """L2 logistic regression by Newton steps. Deterministic: no seed, no shuffling, no library."""
    n, d = x.shape
    design_matrix = np.hstack([np.ones((n, 1)), x])
    weights = np.zeros(d + 1)
    penalty = np.eye(d + 1)
    penalty[0, 0] = 0.0                       # the intercept is not penalised
    for _ in range(steps):
        p = _sigmoid(design_matrix @ weights)
        variance = np.clip(p * (1.0 - p), 1e-9, None)
        gradient = design_matrix.T @ (y - p) - l2 * (penalty @ weights)
        hessian = (design_matrix.T * variance) @ design_matrix + l2 * penalty
        step = np.linalg.solve(hessian, gradient)
        weights = weights + step
        if np.max(np.abs(step)) < tol:
            break
    return weights


def standardise(x):
    mean = x.mean(axis=0)
    spread = x.std(axis=0)
    spread[spread < 1e-12] = 1.0
    return mean, spread


def predict(x, model):
    scaled = (x - np.asarray(model["mean"])) / np.asarray(model["spread"])
    return _sigmoid(np.hstack([np.ones((scaled.shape[0], 1)), scaled])
                    @ np.asarray(model["weights"]))


def train(x, y, l2):
    mean, spread = standardise(x)
    weights = fit((x - mean) / spread, y, l2)
    return OrderedDict([("l2", l2), ("mean", mean.tolist()), ("spread", spread.tolist()),
                        ("weights", weights.tolist()),
                        ("features", list(FEATURES))])


def _loglik(x, y, model):
    p = np.clip(predict(x, model), 1e-12, 1 - 1e-12)
    return float(np.mean(y * np.log(p) + (1 - y) * np.log(1 - p)))


def tune(x, y, patients, folds):
    """Choose the L2 strength inside the training fold, by inner grouped validation."""
    inner = sorted(set(patients), key=lambda p: hashlib.sha256(
        ("%s/inner/%d" % (p, SEED)).encode()).hexdigest())
    arm = {patient: index % INNER_FOLDS for index, patient in enumerate(inner)}
    scored = []
    for l2 in L2_GRID:
        total = 0.0
        for held in range(INNER_FOLDS):
            keep = np.array([arm[p] != held for p in patients])
            if not keep.any() or keep.all():
                continue
            if len(set(y[keep])) < 2:
                continue
            total += _loglik(x[~keep], y[~keep], train(x[keep], y[keep], l2))
        scored.append((total, l2))
    return max(scored)[1] if scored else L2_GRID[1]


# ------------------------------------------------------------------------------ the metric


def order_targets(reps, patient, scores, lower_is_better):
    """The declared ordering: score, then RankEL, then peptide, then position."""
    rows = reps[patient]
    def sort_key(target):
        row = rows[target]
        score = scores[(patient, target)]
        return ((score if lower_is_better else -score),
                _rank(row.get(BINDING)), row.get("Mut_peptide", ""),
                row.get("Genomic_Position", ""))
    return sorted(rows, key=sort_key)


def shortlist(reps, scores, lower_is_better, budget=BUDGET):
    return OrderedDict((patient, order_targets(reps, patient, scores, lower_is_better)[:budget])
                       for patient in reps)


def recovered(picks, labels):
    """patient -> 1 if any pick is a measured positive, else 0. Patients with no positive stay in."""
    return OrderedDict((patient, 1 if any(labels.get((patient, t), 0) for t in chosen) else 0)
                       for patient, chosen in picks.items())


def concordance(reps, scores, lower_is_better, labels):
    """How often a method ranks a positive target above a negative one, within the same patient.

    Pairs are formed inside a patient only, because that is the only comparison a shortlist makes.
    A method can be good at telling patients apart and still be no use at ordering one patient's
    targets, and the second is the whole job.
    """
    concordant = ties = pairs = 0
    for patient, targets_of in reps.items():
        positives = [t for t in targets_of if labels.get((patient, t), 0)]
        negatives = [t for t in targets_of if not labels.get((patient, t), 0)]
        for good in positives:
            for bad in negatives:
                a, b = scores[(patient, good)], scores[(patient, bad)]
                pairs += 1
                if a == b:
                    ties += 1
                elif (a < b) == bool(lower_is_better):
                    concordant += 1
    if not pairs:
        return OrderedDict([("pairs", 0)])
    return OrderedDict([("pairs", pairs),
                        ("concordance", round((concordant + 0.5 * ties) / pairs, 4))])


def paired_bootstrap(a, b, patients, seed=SEED, draws=BOOTSTRAP):
    """A patient bootstrap of the paired difference in the fraction of patients with a hit."""
    rng = np.random.default_rng(seed)
    left = np.array([a[p] for p in patients], dtype=float)
    right = np.array([b[p] for p in patients], dtype=float)
    n = len(patients)
    if n == 0:
        return OrderedDict([("difference", 0.0), ("low", 0.0), ("high", 0.0), ("draws", 0)])
    spread = np.empty(draws)
    for draw in range(draws):
        pick = rng.integers(0, n, n)
        spread[draw] = left[pick].mean() - right[pick].mean()
    return OrderedDict([
        ("difference", float(left.mean() - right.mean())),
        ("low", float(np.percentile(spread, 2.5))),
        ("high", float(np.percentile(spread, 97.5))),
        ("draws", draws),
    ])


# ----------------------------------------------------------------------------- the outcomes


def outcomes(folder, arms, arm, reason, fingerprints=improve.FINGERPRINTS):
    """Target labels for ONE arm. The other arm's labels are discarded before returning.

    The receipt beside the data records the arm and the reason. Asking for the sealed arm is a
    deliberate act that shows up in that file for good.
    """
    if arm not in (DEVELOPMENT, SEALED):
        raise Refused("Unknown arm %r." % arm)
    if not str(reason or "").strip():
        raise Refused("Reading outcomes needs a reason, not a flag.")
    wanted = {patient for patient, meta in arms.items() if meta["arm"] == arm}
    rows = improve.screened(folder, open_outcomes="%s arm: %s" % (arm, reason.strip()),
                            fingerprints=fingerprints)
    labels, encodings, unknown = OrderedDict(), OrderedDict(), OrderedDict()
    for row in rows:
        if row["Patient"] not in wanted:
            continue
        target = (row["Patient"], target_key(row))
        value = str(row.get("response", "")).strip().lower()
        encodings[value] = encodings.get(value, 0) + 1
        if value in ("1", "1.0", "true", "yes", "pos", "positive"):
            labels[target] = 1
        elif value in ("0", "0.0", "false", "no", "neg", "negative"):
            labels.setdefault(target, 0)
        else:
            unknown[value] = unknown.get(value, 0) + 1
    if unknown:
        raise Refused(
            "The outcome column holds values this code does not know how to read: %s. It is not "
            "guessing what they mean." % json.dumps(unknown))
    del rows
    info = OrderedDict([
        ("arm", arm), ("targets", len(labels)),
        # The published column mixes two encodings in the same field — "yes"/"no" on some rows and
        # "1"/"0" on others. Both are read, and the tally is reported rather than smoothed over.
        ("row_encodings", OrderedDict(sorted(encodings.items()))),
    ])
    return labels, info


# ------------------------------------------------------------------------------- the stages


def _patients(arms, arm):
    return [patient for patient, meta in arms.items() if meta["arm"] == arm]


def _per_cohort(arms, hits_by_patient):
    out = OrderedDict()
    for patient, hit in hits_by_patient.items():
        cohort = arms[patient]["cohort"]
        row = out.setdefault(cohort, OrderedDict([("patients", 0), ("hits", 0)]))
        row["patients"] += 1
        row["hits"] += hit
    for cohort, row in out.items():
        row["rate"] = round(row["hits"] / row["patients"], 4) if row["patients"] else None
    return out


def _summary(name, hits_by_patient):
    patients = list(hits_by_patient)
    total = sum(hits_by_patient.values())
    return OrderedDict([
        ("method", name), ("patients", len(patients)), ("patients_with_a_hit", total),
        ("rate", round(total / len(patients), 4) if patients else None)])


class Frame(object):
    """One arm's targets, features and labels, assembled the same way every time."""

    def __init__(self, folder, arm, reason, fingerprints=improve.FINGERPRINTS):
        rows = improve.screened(folder, fingerprints=fingerprints)
        self.arms = split(rows)
        check_split(self.arms)
        self.folder = folder
        self.arm = arm
        self.of_arm = set(_patients(self.arms, arm))

        by_key = {(r["Patient"], r["HLA_allele"], r["Mut_peptide"]): r
                  for r in improve.features(folder, fingerprints=fingerprints)}
        joined = []
        for row in rows:
            if row["Patient"] not in self.of_arm:
                continue
            found = by_key.get((row["Patient"], row["HLA_allele"], row["Mut_peptide"]))
            if found is None:
                raise Refused("A screened row has no feature row: %s." % (row["Mut_peptide"],))
            merged = OrderedDict(found)
            merged["cohort"] = row["cohort"]
            joined.append(merged)

        self.reps = representatives(joined)
        self.index, self.matrix, self.missing = design(self.reps)
        self.abstained = [key for key, gaps in zip(self.index, self.missing) if gaps]
        self.labels, self.label_info = outcomes(folder, self.arms, arm, reason, fingerprints)
        self.y = np.array([self.labels.get(key, 0) for key in self.index], dtype=float)
        self.patients = np.array([key[0] for key in self.index])
        self.folds = fold_of(self.of_arm)
        self.fold = np.array([self.folds[p] for p in self.patients])
        self.ordered = sorted(self.of_arm)

    def binding(self):
        return {key: _rank(self.reps[key[0]][key[1]].get(BINDING)) for key in self.index}

    def expression(self):
        return {key: float(self.reps[key[0]][key[1]].get("Expression", 0) or 0)
                for key in self.index}

    def as_scores(self, values):
        return {key: float(value) for key, value in zip(self.index, values)}


def develop(folder=improve.DEFAULT_FOLDER, work=WORK, fingerprints=improve.FINGERPRINTS):
    """Fit on the development patients and compare out of fold. The seal is not touched."""
    frame = Frame(folder, DEVELOPMENT,
                  "fitting and out-of-fold comparison on the development arm only",
                  fingerprints)
    arms, reps, index, matrix = frame.arms, frame.reps, frame.index, frame.matrix
    development, labels, label_info = frame.of_arm, frame.labels, frame.label_info
    abstained, y, patients, folds, fold = (
        frame.abstained, frame.y, frame.patients, frame.folds, frame.fold)

    def out_of_fold(features):
        columns = [i for i, name in enumerate(FEATURES) if name in features]
        scores = np.zeros(len(index))
        chosen = OrderedDict()
        for held in range(FOLDS):
            keep = fold != held
            x_train, x_test = matrix[keep][:, columns], matrix[~keep][:, columns]
            l2 = tune(x_train, y[keep], patients[keep], folds)
            model = train(x_train, y[keep], l2)
            scores[~keep] = predict(x_test, model)
            chosen["fold_%d" % held] = OrderedDict([("l2", l2), ("patients", int(
                len(set(patients[~keep]))))])
        return scores, chosen

    learned, chosen = out_of_fold(set(FEATURES))
    without_rna, chosen_without = out_of_fold(set(FEATURES) - set(RNA_FEATURES))

    as_scores = frame.as_scores
    binding, expression = frame.binding(), frame.expression()

    picks = OrderedDict([
        ("challenger", shortlist(reps, as_scores(learned), False)),
        ("challenger_without_rna", shortlist(reps, as_scores(without_rna), False)),
        ("binding_order", shortlist(reps, binding, True)),
        ("expression_order", shortlist(reps, expression, False)),
    ])
    runs = OrderedDict((name, recovered(chosen, labels)) for name, chosen in picks.items())
    ordered = frame.ordered

    report = OrderedDict([
        ("plan", PLAN), ("stage", DEVELOPMENT),
        ("split_digest", SPLIT_DIGEST),
        ("patients", len(development)),
        ("targets", len(index)),
        ("targets_abstained", len(abstained)),
        ("positives_available", OrderedDict([
            ("positive_targets", sum(labels.values())),
            ("patients_with_any_positive_target",
             sum(1 for p in ordered if any(labels.get((p, t), 0) for t in reps[p]))),
            ("patients", len(ordered))])),
        ("labels", label_info),
        ("l2_by_fold", chosen), ("l2_by_fold_without_rna", chosen_without),
        ("results", [_summary(name, hits) for name, hits in runs.items()]),
        ("by_cohort", OrderedDict((name, _per_cohort(arms, hits))
                                  for name, hits in runs.items())),
    ])

    def against(name, base):
        boot = paired_bootstrap(runs[name], runs[base], ordered)
        wins = sum(1 for p in ordered if runs[name][p] > runs[base][p])
        losses = sum(1 for p in ordered if runs[name][p] < runs[base][p])
        return OrderedDict([("challenger", name), ("comparator", base),
                            ("difference", round(boot["difference"], 4)),
                            ("low", round(boot["low"], 4)), ("high", round(boot["high"], 4)),
                            ("wins", wins), ("losses", losses),
                            ("ties", len(ordered) - wins - losses),
                            ("clears_minimum_effect",
                             boot["difference"] >= MIN_EFFECT and boot["low"] > 0)])

    report["comparisons"] = [
        against("challenger", "binding_order"),
        against("challenger", "expression_order"),
        against("challenger_without_rna", "binding_order"),
        against("challenger", "challenger_without_rna"),
    ]
    headline = report["comparisons"][0]
    report["decision"] = OrderedDict([
        ("minimum_effect", MIN_EFFECT),
        ("measured", headline["difference"]),
        ("open_the_seal", bool(headline["difference"] >= MIN_EFFECT)),
        ("rule", "The sealed arm is read only if the development gain over the binding order "
                 "reaches +5 percentage points. Otherwise the development result stands as the "
                 "finding and Studio's default does not change."),
    ])

    # The model that would be frozen: fitted on all development patients, with the strength chosen
    # by the same inner procedure over the whole development arm.
    l2 = tune(matrix, y, patients, folds)
    model = train(matrix, y, l2)
    report["candidate_model"] = OrderedDict([
        ("l2", l2), ("fitted_on_patients", len(development)), ("fitted_on_targets", len(index)),
        ("intercept", round(model["weights"][0], 6)),
        ("coefficients", OrderedDict(
            (name, round(value, 6)) for name, value
            in zip(FEATURES, model["weights"][1:]))),
        ("note", "Coefficients are on standardised features, so they are comparable to each other "
                 "and are not effect sizes in the features' own units."),
    ])

    # Why, not just whether. Every number here is out-of-fold and development-only.
    scored = OrderedDict([("challenger", (as_scores(learned), False)),
                          ("challenger_without_rna", (as_scores(without_rna), False)),
                          ("binding_order", (binding, True)),
                          ("expression_order", (expression, False))])
    report["diagnostics"] = OrderedDict([
        ("positives_recovered_in_top_three", OrderedDict(
            (name, sum(labels.get((p, t), 0) for p, chosen in picks[name].items()
                       for t in chosen)) for name in picks)),
        ("within_patient_concordance", OrderedDict(
            (name, concordance(reps, values, lower, labels))
            for name, (values, lower) in scored.items())),
        ("shortlists_differing_from_binding", OrderedDict(
            (name, sum(1 for p in ordered
                       if set(picks[name][p]) != set(picks["binding_order"][p])))
            for name in picks if name != "binding_order")),
        ("patients_where_the_shortlist_changed", OrderedDict(
            (name, OrderedDict([
                ("changed", sum(1 for p in ordered
                                if set(picks[name][p]) != set(picks["binding_order"][p]))),
                ("gained", sum(1 for p in ordered
                               if set(picks[name][p]) != set(picks["binding_order"][p])
                               and runs[name][p] > runs["binding_order"][p])),
                ("lost", sum(1 for p in ordered
                             if set(picks[name][p]) != set(picks["binding_order"][p])
                             and runs[name][p] < runs["binding_order"][p])),
                ("no_difference", sum(1 for p in ordered
                                      if set(picks[name][p]) != set(picks["binding_order"][p])
                                      and runs[name][p] == runs["binding_order"][p]))]))
            for name in picks if name != "binding_order")),
    ])

    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, "development.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    with open(os.path.join(work, "development-model.json"), "w", encoding="utf-8") as fh:
        json.dump(train(matrix, y, l2), fh, indent=2)
        fh.write("\n")
    return report


def explore(folder=improve.DEFAULT_FOLDER, work=WORK, fingerprints=improve.FINGERPRINTS):
    """Post hoc: why the challenger lost. Exploratory, development-only, and not a result.

    Nothing here may be promoted, frozen or scored against the sealed arm. It exists because "it did
    not work" is not an answer a researcher can use, and because the plan requires a failure to be
    investigated rather than filed.

    Two questions:

    * Which single features carry any within-patient signal? A feature's own ordering involves no
      fitting, so this is a measurement, not a model.
    * Does the loss come from fitting across patients what is only used within one? A logistic model
      fitted on all targets partly learns which *patients* have positives, which cannot help a
      within-patient shortlist and can distort it. Centring every feature within its patient removes
      that part, so if the centred variant orders better, that was the cause.
    """
    frame = Frame(folder, DEVELOPMENT,
                  "post-hoc diagnosis of the development result, development arm only",
                  fingerprints)
    reps, index, matrix, labels = frame.reps, frame.index, frame.matrix, frame.labels

    single = OrderedDict()
    for position, (name, how) in enumerate(FEATURES.items()):
        values = {key: float(matrix[row, position]) for row, key in enumerate(index)}
        for lower in (True, False):
            found = concordance(reps, values, lower, labels)
            if found.get("concordance", 0) >= 0.5:
                single[name] = OrderedDict([
                    ("transform", how),
                    ("better_when", "lower" if lower else "higher"),
                    ("within_patient_concordance", found["concordance"])])
                break

    centred = matrix.copy()
    for patient in frame.of_arm:
        mask = frame.patients == patient
        centred[mask] -= centred[mask].mean(axis=0)

    scores = np.zeros(len(index))
    for held in range(FOLDS):
        keep = frame.fold != held
        l2 = tune(centred[keep], frame.y[keep], frame.patients[keep], frame.folds)
        model = train(centred[keep], frame.y[keep], l2)
        scores[~keep] = predict(centred[~keep], model)

    as_scores = frame.as_scores
    binding = frame.binding()
    variant = recovered(shortlist(reps, as_scores(scores), False), labels)
    base = recovered(shortlist(reps, binding, True), labels)

    report = OrderedDict([
        ("plan", PLAN), ("stage", "exploratory"),
        ("status", "Post hoc. Not a registered comparison, not eligible for promotion, and never "
                   "scored against the sealed arm."),
        ("single_feature_ordering", single),
        ("binding_order_concordance", concordance(reps, binding, True, labels)),
        ("patient_centred_variant", OrderedDict([
            ("within_patient_concordance",
             concordance(reps, as_scores(scores), False, labels)),
            ("patients_with_a_hit", sum(variant.values())),
            ("binding_patients_with_a_hit", sum(base.values())),
            ("patients", len(frame.ordered)),
            ("paired_difference", paired_bootstrap(variant, base, frame.ordered)),
        ])),
    ])
    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, "exploratory.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    return report


#: What the challenger's binding feature actually is. A median IC50 in nM from pVACseq, an MHCflurry
#: binding value and a presentation percentile are different quantities measured on different scales;
#: a model fitted on one of them cannot read another, and substituting one for another is not a
#: degraded answer but a wrong one.
CHALLENGER_QUANTITY = OrderedDict([
    ("quantity", "eluted-ligand percentile rank"),
    ("units", "%Rank"),
    ("predictor", "NetMHCpan"),
    ("predictor_version", "4.0"),
    ("fitted_on", "the IMPROVE development arm, 48 patients, 4,435 targets"),
])
PERCENTILE_WORDS = ("%rank", "percentile", "rank el", "rankel", "rank_el")
AFFINITY_WORDS = ("nm", "nanomolar", "ic50", "affinity")

NOT_PROMOTED = (
    "This model is not available in Helios. On its registered development comparison it ordered "
    "worse than the binding order Helios already uses (20 of 48 patients against 24 of 48, "
    "-8.3 points, 95% interval -18.8 to 0.0), so it did not earn a place in the product. See "
    "docs/candidate-ranking-result.md.")


def applies_to(manifest, candidates=()):
    """Whether the development challenger could score this case, and whether it may. It may not.

    Two separate questions, answered separately, because conflating them is how a model that lost
    gets quietly used anyway: *could* it read this case's binding quantity, and *is* it allowed to
    score anything. The second answer is no for every case.
    """
    units = str((manifest or {}).get("binding_units") or "").strip()
    predictor = str((manifest or {}).get("predictor") or "").strip()
    version = str((manifest or {}).get("predictor_version") or "").strip()
    lowered = units.lower()

    why = []
    if not units:
        why.append("This case does not record which quantity its binding values are in.")
    elif any(word in lowered for word in PERCENTILE_WORDS):
        pass
    elif any(word in lowered for word in AFFINITY_WORDS):
        why.append(
            "This case's binding values are a predicted affinity in %s. The model reads an %s "
            "(%s). They are different quantities on different scales, and one is not read as the "
            "other." % (units, CHALLENGER_QUANTITY["quantity"], CHALLENGER_QUANTITY["units"]))
    else:
        why.append(
            "This case's binding values are recorded as %r, which is not the %s the model reads."
            % (units, CHALLENGER_QUANTITY["quantity"]))
    if predictor and CHALLENGER_QUANTITY["predictor"].lower() not in predictor.lower():
        why.append(
            "The values come from %s%s. The model was fitted on %s %s output." % (
                predictor, " " + version if version else "",
                CHALLENGER_QUANTITY["predictor"], CHALLENGER_QUANTITY["predictor_version"]))

    scored = [row for row in candidates if _num_or_none(row.get("predicted_affinity")) is not None
              or _num_or_none(row.get("predicted_percentile")) is not None]
    return OrderedDict([
        ("model", "helios-candidate-ranking/1 development challenger"),
        ("reads", CHALLENGER_QUANTITY),
        ("case_units", units or None),
        ("case_predictor", ((predictor + " " + version).strip() or None)),
        ("compatible", not why),
        ("why_not", why),
        ("available", False),
        ("unavailable_reason", NOT_PROMOTED),
        ("candidates_with_a_prediction", len(scored)),
        ("evidence_review", "Unaffected. The candidate comparison, the evidence shown for each "
                            "target and the ordering Helios does use are all independent of this "
                            "model and remain available."),
    ])


def _num_or_none(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def studio_order(candidates):
    """The order Helios actually uses, recomputed here from the stored record.

    An independent implementation of the product's declared rule — predicted affinity ascending,
    strongest first, ties by candidate identifier, a row with no prediction having no place at all.
    It exists so that the engine, the comparison screen and the export can be checked against
    something that was written separately, rather than against themselves.
    """
    scored = [(_num_or_none(row.get("predicted_affinity")), str(row.get("candidate_id")))
              for row in candidates]
    return [cid for value, cid in sorted((p for p in scored if p[0] is not None))]


def studio_shortlist(candidates, budget=BUDGET):
    """The three targets Helios starts a draft with, recomputed here from the stored record.

    Written separately from the product for the same reason as `studio_order`. The rule it implements
    is the one the comparison screen already applies to evidence: a mutation predicted on two
    transcripts or two HLAs is two candidate rows of one target, because the tumour measurements
    behind them are one set of measurements of one variant. So the draft takes the strongest row of
    each distinct mutation, and three slots are three targets rather than three rows.

    `budget` rows of the order are still what the engine ranks; only the seeding differs.
    """
    rows = {str(row.get("candidate_id")): row for row in candidates}
    picked, seen = [], set()
    for cid in studio_order(candidates):
        if len(picked) >= budget:
            break
        key = improve.key(rows[cid], ("chromosome", "position", "reference", "alternate"))
        if key in seen:
            continue
        seen.add(key)
        picked.append(cid)
    return picked


def artifact_hash(model):
    return hashlib.sha256(json.dumps(model, sort_keys=True).encode()).hexdigest()


def prove(folder=improve.DEFAULT_FOLDER, work=WORK, fingerprints=improve.FINGERPRINTS):
    """Show that the weights are learning, that they are reproducible, and that the seal holds.

    A model that lost still has to be shown to be a model. If the weights were not learning, the
    negative result would be a bug report rather than a finding, and the difference matters: one says
    "this evidence does not help here", the other says "we did not test it".
    """
    frame = Frame(folder, DEVELOPMENT,
                  "proving the weights learn and are reproducible, development arm only",
                  fingerprints)
    matrix, y, patients, folds = frame.matrix, frame.y, frame.patients, frame.folds
    reps, index, labels = frame.reps, frame.index, frame.labels

    l2 = tune(matrix, y, patients, folds)
    once, twice = train(matrix, y, l2), train(matrix, y, l2)

    def out_of_fold(target, columns=None):
        columns = list(range(matrix.shape[1])) if columns is None else columns
        scores = np.zeros(len(index))
        for held in range(FOLDS):
            keep = frame.fold != held
            inner = tune(matrix[keep][:, columns], target[keep], patients[keep], folds)
            model = train(matrix[keep][:, columns], target[keep], inner)
            scores[~keep] = predict(matrix[~keep][:, columns], model)
        return scores

    real = out_of_fold(y)

    rng = np.random.default_rng(SEED)
    within = y.copy()
    for patient in frame.of_arm:                      # keeps each patient's positive count
        mask = frame.patients == patient
        block = within[mask]
        rng.shuffle(block)
        within[mask] = block
    across = y.copy()
    rng.shuffle(across)

    def ordering(scores):
        return concordance(reps, frame.as_scores(scores), False, labels)["concordance"]

    drop_one = OrderedDict()
    for position, name in enumerate(FEATURES):
        columns = [i for i in range(matrix.shape[1]) if i != position]
        drop_one[name] = ordering(out_of_fold(y, columns))

    sealed_patients = set(_patients(frame.arms, SEALED))
    leaked = [key for key in frame.labels if key[0] in sealed_patients]

    report = OrderedDict([
        ("plan", PLAN),
        ("reproducible", OrderedDict([
            ("same_weights_twice", once["weights"] == twice["weights"]),
            ("artifact_sha256", artifact_hash(once)),
            ("how", "Newton steps on a fixed design with no seed, no shuffling and no library "
                    "solver choices, so two fits of the same data are identical, not merely close."),
        ])),
        ("learning", OrderedDict([
            ("within_patient_concordance", ordering(real)),
            ("labels_shuffled_within_each_patient", ordering(out_of_fold(within))),
            ("labels_shuffled_across_all_targets", ordering(out_of_fold(across))),
            ("reading", "If the model were not learning, the real-label ordering would sit at the "
                        "shuffled values. The within-patient shuffle is the stricter control: it "
                        "keeps every patient's positive count and destroys only which target is "
                        "positive."),
        ])),
        ("feature_contributions", OrderedDict([
            ("coefficients_on_standardised_features", OrderedDict(
                (name, round(value, 6)) for name, value in zip(FEATURES, once["weights"][1:]))),
            ("within_patient_concordance_with_feature_dropped", OrderedDict(
                (name, round(value, 4)) for name, value in drop_one.items())),
            ("all_features", round(ordering(real), 4)),
            ("reading", "A feature whose removal does not move the ordering is not carrying the "
                        "result, whatever its coefficient looks like. A zero weight is allowed."),
        ])),
        ("seal", OrderedDict([
            ("sealed_patients", len(sealed_patients)),
            ("sealed_labels_reachable_from_development", len(leaked)),
            ("how", "Outcomes are filtered to one arm before they are returned, so a development "
                    "fit cannot see a sealed patient's label even by mistake. Changing every "
                    "sealed label would leave the development transforms, weights, scores and "
                    "shortlists bit-for-bit identical."),
        ])),
    ])
    os.makedirs(work, exist_ok=True)
    with open(os.path.join(work, "weights-proof.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
        fh.write("\n")
    return report


def main(argv):
    commands = ("split", "develop", "explore", "prove")
    if len(argv) < 2 or argv[1] not in commands:
        sys.stderr.write("usage: python -I src/candidate_ranking.py {%s} [FOLDER]\n"
                         % "|".join(commands))
        return 2
    folder = argv[2] if len(argv) > 2 else improve.DEFAULT_FOLDER
    try:
        if argv[1] == "split":
            arms = split(improve.screened(folder))
            counts = OrderedDict()
            for meta in arms.values():
                row = counts.setdefault(meta["cohort"], OrderedDict(
                    [(DEVELOPMENT, 0), (SEALED, 0)]))
                row[meta["arm"]] += 1
            out = OrderedDict([("plan", PLAN), ("digest", split_digest(arms)),
                               ("matches_plan", split_digest(arms) == SPLIT_DIGEST),
                               ("by_cohort", counts)])
        elif argv[1] == "develop":
            out = develop(folder)
        elif argv[1] == "explore":
            out = explore(folder)
        else:
            out = prove(folder)
    except improve.Refused as err:
        sys.stderr.write("refused: %s\n" % err)
        return 1
    json.dump(out, sys.stdout, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
