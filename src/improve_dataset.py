"""Read the IMPROVE research tables without reading their outcomes.

The IMPROVE study (Borch et al. 2024) published, alongside its paper, the neopeptide
tables behind its T-cell screening. Those tables are the only human records we have found
with (a) per-peptide recognition measured one peptide at a time, (b) enough patients to
compare two orderings patient by patient, and (c) an explicitly separate file of peptides
that were predicted but never screened. The third point is why this module exists at all:
"not screened" and "screened and negative" are different facts, and a reader that mixes
them manufactures negatives out of absence.

Three rules are enforced here rather than remembered:

* The outcome columns are sealed. ``screened()`` drops them. Reading them takes an
  explicit reason and leaves a dated receipt on disk next to the data, so an evaluation
  that peeked cannot later be described as one that did not.
* A table whose data rows are wider than its header is refused. One of the published
  files carries an unnamed leading index column, so reading it by header name shifts
  every field by one and silently answers with the wrong column. The caller has to say
  it expects that shape.
* The files are fingerprinted. A table that is not the release we inspected is refused
  rather than quietly analysed, because every count recorded in
  ``docs/improve-dataset.md`` is a claim about those exact bytes.

The data itself is never committed: it lives under ``.data-cache/``, which is ignored.
This module is the tested adapter, and ``audit`` is the reproducible command.
"""

from __future__ import annotations

import csv
import datetime
import hashlib
import json
import os
import sys
from collections import OrderedDict

PROFILE = "helios-improve-adapter/1"

# The outcome of the T-cell screen. "identity" and "validation" are the two secondary
# outcome columns; all three are withheld by default.
SEALED = ("response", "identity", "validation")

SCREENED = "01_Validated_neoepitopes.txt"
UNSCREENED = "01_Not_validated_neoepitopes_extra.txt"
FEATURES = "03_3_final_peptide_features_Partition_for_CV.txt"
CEDAR = "01_cedar_benchmark_neoepitopes.tsv"

#: The release these fingerprints and every count in the findings document come from.
RELEASE = OrderedDict([
    ("repository", "https://github.com/SRHgroup/IMPROVE_paper"),
    ("commit", "c67094276b52358b5202ad9e5597acd87888ea1d"),
    ("commit_date", "2025-05-18"),
    ("archive", "data.zip"),
    ("archive_sha256", "adf02eb5054a8aa4b6eccd3b6e0ff1200889d41ae05655fd6e55c5c347f720d9"),
    ("archive_bytes", 103626234),
    ("paper", "https://doi.org/10.3389/fimmu.2024.1360281"),
    ("paper_licence", "CC BY (article text); the repository carries no licence file of its own"),
    ("reuse", "not yet confirmed in writing by the authors"),
])

#: name -> (bytes, sha256). A file that does not match is refused.
FINGERPRINTS = OrderedDict([
    (SCREENED, (4574862, "b27854c98a34b6bb83af248979cc3ea121534fa2e8d9e97415654dc0c0a95c95")),
    (UNSCREENED, (8097273, "3e739b967c5887678b9bf2489927ec338aa9c662e0f42d661734d046591366c2")),
    (FEATURES, (15857933, "382edf8a372b9907c917b83714927abf321a88e83f8ed89a86a5ade476d23fe6")),
    (CEDAR, (207971, "8ffee8e234eae7ecd7098a28d54648f5714b368f2e7b90db5e8658e453dde34d")),
])

#: Where the cache lives when the caller does not say.
DEFAULT_FOLDER = os.path.join(".data-cache", "vaccine-benchmark-1", "improve")

#: The unnamed leading column in the unscreened file. Named, not guessed at.
ROW_INDEX = "_row_index"

#: One assayed target is one mutation in one patient. Rows are peptide x allele tests of
#: the same mutation, so counting rows would count one target several times over.
TARGET = ("Patient", "Genomic_Position")

RECEIPT = "seal-opened.log"


class Refused(Exception):
    """The adapter will not answer, and says why."""


def _digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_file(folder, name, fingerprints=FINGERPRINTS):
    """Return the recorded identity of ``name``, or refuse."""
    path = os.path.join(folder, name)
    if not os.path.exists(path):
        raise Refused(
            "%s is not in %s. The IMPROVE tables are not committed; see "
            "docs/improve-dataset.md for how to fetch them." % (name, folder))
    size = os.path.getsize(path)
    want = fingerprints.get(name)
    got = _digest(path)
    if want is None:
        return OrderedDict([("name", name), ("bytes", size), ("sha256", got),
                            ("recorded", False)])
    if (size, got) != want:
        raise Refused(
            "%s is not the release this adapter was written against. Expected %d bytes "
            "sha256 %s, found %d bytes sha256 %s. Every count in docs/improve-dataset.md "
            "is a claim about the expected bytes, so this file is not analysed."
            % (name, want[0], want[1], size, got))
    return OrderedDict([("name", name), ("bytes", size), ("sha256", got), ("recorded", True)])


def read_table(path, leading_index=False):
    """Read a tab-separated table, refusing one whose rows are wider than its header.

    ``leading_index`` says the caller expects exactly one unnamed leading column, which
    is then read under :data:`ROW_INDEX` instead of shifting every named field by one.
    """
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise Refused("%s is empty." % os.path.basename(path))
        first = next(reader, None)
        if first is None:
            return [name.strip() for name in header], []
        extra = len(first) - len(header)
        if extra and not (extra == 1 and leading_index):
            raise Refused(
                "%s has %d header names over %d data fields. Reading it by header name "
                "would answer with the wrong column, so it is refused. Pass "
                "leading_index=True only if the extra field is a leading row index."
                % (os.path.basename(path), len(header), len(first)))
        names = [name.strip() for name in header]
        if extra == 1:
            names = [ROW_INDEX] + names
        rows = []
        for raw in [first] + list(reader):
            if len(raw) != len(names):
                raise Refused(
                    "%s row %d has %d fields where the header has %d."
                    % (os.path.basename(path), len(rows) + 2, len(raw), len(names)))
            rows.append(OrderedDict(zip(names, (v.strip() for v in raw))))
        return names, rows


def _note_seal(folder, reason, columns):
    line = json.dumps(OrderedDict([
        ("opened", datetime.datetime.now(datetime.timezone.utc)
            .replace(microsecond=0).isoformat().replace("+00:00", "Z")),
        ("profile", PROFILE),
        ("columns", list(columns)),
        ("reason", reason),
    ]), separators=(",", ":"))
    try:
        with open(os.path.join(folder, RECEIPT), "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
    except OSError:
        raise Refused(
            "The outcome columns were not read, because the receipt at %s could not be "
            "written. An evaluation that cannot record its own peek does not get one."
            % os.path.join(folder, RECEIPT))
    return line


def screened(folder=DEFAULT_FOLDER, open_outcomes=None, fingerprints=FINGERPRINTS):
    """The 17,520 rows that went to T-cell screening, without their outcomes.

    ``open_outcomes`` is a non-empty sentence saying why the outcomes are being read. It
    leaves a receipt beside the data. Anything else keeps the seal.
    """
    check_file(folder, SCREENED, fingerprints)
    _, rows = read_table(os.path.join(folder, SCREENED))
    if open_outcomes:
        if not str(open_outcomes).strip():
            raise Refused("Opening the outcome columns needs a reason, not a flag.")
        _note_seal(folder, str(open_outcomes).strip(), SEALED)
        return rows
    for row in rows:
        for column in SEALED:
            row.pop(column, None)
    return rows


def unscreened(folder=DEFAULT_FOLDER, fingerprints=FINGERPRINTS):
    """Peptides predicted for these same patients that were never screened.

    These rows carry no outcome column at all. They are not negatives, and this adapter
    offers no way to treat them as any.
    """
    check_file(folder, UNSCREENED, fingerprints)
    _, rows = read_table(os.path.join(folder, UNSCREENED), leading_index=True)
    return rows


def cedar(folder=DEFAULT_FOLDER, fingerprints=FINGERPRINTS):
    """The CEDAR benchmark table bundled with the same release, outcomes dropped.

    This file carries an unnamed leading row index, like the unscreened table.
    """
    check_file(folder, CEDAR, fingerprints)
    _, rows = read_table(os.path.join(folder, CEDAR), leading_index=True)
    for row in rows:
        for column in SEALED:
            row.pop(column, None)
    return rows


def features(folder=DEFAULT_FOLDER, fingerprints=FINGERPRINTS):
    """The cross-validation feature table, outcomes dropped.

    It is row-for-row the same 17,520 assays as :func:`screened`, keyed by patient, allele
    and mutant peptide, and carries the prediction-time features a challenger would use.
    """
    check_file(folder, FEATURES, fingerprints)
    _, rows = read_table(os.path.join(folder, FEATURES))
    for row in rows:
        for column in SEALED:
            row.pop(column, None)
    return rows


def key(row, fields):
    return tuple(row.get(field, "") for field in fields)


def targets(rows, fields=TARGET):
    """patient -> target -> list of assay rows, counting one mutation once."""
    out = OrderedDict()
    for row in rows:
        patient = row.get("Patient", "")
        out.setdefault(patient, OrderedDict()).setdefault(
            key(row, fields)[1:], []).append(row)
    return out


def eligible(rows, minimum=4, fields=TARGET):
    """Patients with more than three comparable distinct targets.

    The primary metric compares the top three targets of two orderings, so a patient with
    three or fewer cannot distinguish them: both methods return the same set.
    """
    grouped = targets(rows, fields)
    return OrderedDict((patient, len(found)) for patient, found in grouped.items()
                       if len(found) >= minimum)


def shared(left, right, fields):
    """How many distinct keys two row sets have in common."""
    a = {key(row, fields) for row in left}
    b = {key(row, fields) for row in right}
    return OrderedDict([("left", len(a)), ("right", len(b)), ("shared", len(a & b))])


def _spread(values):
    values = sorted(values)
    if not values:
        return OrderedDict([("n", 0)])
    mid = len(values) // 2
    median = values[mid] if len(values) % 2 else (values[mid - 1] + values[mid]) / 2
    return OrderedDict([("n", len(values)), ("min", values[0]),
                        ("median", median), ("max", values[-1])])


def audit(folder=DEFAULT_FOLDER, fingerprints=FINGERPRINTS):
    """Everything this project knows about the IMPROVE tables, recomputed from the files.

    No outcome column is read. Nothing here is a model, a score or a result; it is the
    shape of the data, which is what decides whether an evaluation is possible at all.
    """
    report = OrderedDict([("profile", PROFILE), ("release", RELEASE), ("folder", folder)])
    report["files"] = [check_file(folder, name, fingerprints) for name in fingerprints]

    rows = screened(folder, fingerprints=fingerprints)
    extra = unscreened(folder, fingerprints=fingerprints)
    bench = cedar(folder, fingerprints=fingerprints)
    feat = features(folder, fingerprints=fingerprints)

    grouped = targets(rows)
    fit = eligible(rows)
    per_target = [len(hits) for found in grouped.values() for hits in found.values()]

    report["sealed_columns_present"] = [
        column for column in SEALED
        if column in read_table(os.path.join(folder, SCREENED))[0]]
    report["sealed_columns_read"] = []
    report["screened"] = OrderedDict([
        ("assay_rows", len(rows)),
        ("patients", len(grouped)),
        ("distinct_peptides", len({row["Mut_peptide"] for row in rows})),
        ("distinct_targets", sum(len(found) for found in grouped.values())),
        ("distinct_genes", len({row["Gene_Symbol"] for row in rows})),
        ("assay_rows_per_patient", _spread([
            sum(len(h) for h in found.values()) for found in grouped.values()])),
        ("targets_per_patient", _spread([len(found) for found in grouped.values()])),
        ("assay_rows_per_target", _spread(per_target)),
        ("single_row_targets", sum(1 for n in per_target if n == 1)),
        ("duplicate_assay_keys",
            len(rows) - len({key(row, ("Patient", "HLA_allele", "Mut_peptide"))
                             for row in rows})),
    ])
    report["eligible_patients"] = OrderedDict([
        ("rule", "more than three distinct targets in the screened pool"),
        ("patients", len(fit)),
        ("of", len(grouped)),
        ("excluded", sorted(set(grouped) - set(fit))),
    ])

    extra_by_patient = OrderedDict()
    for row in extra:
        extra_by_patient.setdefault(row.get("Patient", ""), []).append(row)
    both = set(grouped) & set(extra_by_patient)
    report["unscreened"] = OrderedDict([
        ("rows", len(extra)),
        ("patients", len(extra_by_patient)),
        ("outcome_columns", [c for c in SEALED if extra and c in extra[0]]),
        ("patients_in_both", len(both)),
        ("screened_only", len(set(grouped) - set(extra_by_patient))),
        ("unscreened_only", len(set(extra_by_patient) - set(grouped))),
        ("screened_share_of_pool", _spread([
            round(sum(len(h) for h in grouped[p].values())
                  / (sum(len(h) for h in grouped[p].values()) + len(extra_by_patient[p])), 3)
            for p in sorted(both)])),
    ])

    def rank_share(group, limit):
        have = [r for r in group if r.get("Mut_MHCrank_EL", "")]
        if not have:
            return None
        kept = sum(1 for r in have if float(r["Mut_MHCrank_EL"]) <= limit)
        return round(kept / len(have), 4)

    report["selection_bias"] = OrderedDict([
        ("note", "Screening was not a random sample of the predicted pool: the study "
                 "applied a per-patient binding-rank threshold, so the screened rows are "
                 "stronger binders than the rows left unscreened."),
        ("screened_rank_le_0.5", rank_share(rows, 0.5)),
        ("unscreened_rank_le_0.5", rank_share(extra, 0.5)),
        ("screened_rank_le_2.0", rank_share(rows, 2.0)),
        ("unscreened_rank_le_2.0", rank_share(extra, 2.0)),
    ])

    missing = OrderedDict()
    for row in rows:
        for column, value in row.items():
            if value == "" or value.upper() in ("NA", "NAN"):
                missing[column] = missing.get(column, 0) + 1
    report["missing_values"] = OrderedDict(
        sorted(missing.items(), key=lambda kv: -kv[1]))

    report["overlap_with_bundled_benchmark"] = OrderedDict([
        ("benchmark", CEDAR),
        ("rows", len(bench)),
        ("by_allele_and_peptide", shared(rows, bench, ("HLA_allele", "Mut_peptide"))),
        ("by_peptide", shared(rows, bench, ("Mut_peptide",))),
    ])
    report["feature_table"] = OrderedDict([
        ("rows", len(feat)),
        ("columns", len(feat[0]) if feat else 0),
        ("joins_one_to_one", shared(rows, feat,
                                    ("Patient", "HLA_allele", "Mut_peptide"))),
    ])
    return report


def main(argv):
    if len(argv) < 2 or argv[1] not in ("audit",):
        sys.stderr.write("usage: python -I src/improve_dataset.py audit [FOLDER]\n")
        return 2
    folder = argv[2] if len(argv) > 2 else DEFAULT_FOLDER
    try:
        report = audit(folder)
    except Refused as err:
        sys.stderr.write("refused: %s\n" % err)
        return 1
    json.dump(report, sys.stdout, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
