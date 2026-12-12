"""Gene response: measured RNA of one gene in one cell population, before and after an intervention.

The researcher uploads a coded sample manifest and a gene-expression table (one column per measurement), and
optionally a table of up to ten candidates the lab is considering or has given. Each candidate carries a status:
proposed, documented as administered, or unknown. A file without a status loads as unknown; administration is
never inferred from how many rows a file has. The view shows what was measured: the paired values, their unit,
the signed change, cell counts and source. It never fits a model and predicts nothing. A change in how many
cells a population has (composition) is reported apart from a change in RNA inside it.

    python src/gene_response.py example
    python src/gene_response.py view --patient LPL-001 --gene FOS --population "tumor mature B"
    python src/gene_response.py view MANIFEST EXPRESSION [--candidates FILE] --patient P --gene G ...

Both commands print the JSON the workspace page shows. Research use only; no treatment recommendation.
"""
import argparse
import csv
import io
import json
import math
import re
from collections import OrderedDict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE_DIR = ROOT / "examples" / "gene-response" / "gse243545"
EXAMPLE_FILES = OrderedDict([
    ("manifest.csv", "coded sample manifest: one row per patient, time point and cell population"),
    ("expression.csv", "gene-expression table: one row per gene, one column per measurement"),
    ("candidates.csv", "vaccine candidates: one idiotype per patient, each documented as administered, with the "
                       "published T-cell evidence"),
])
EXAMPLE_ABOUT = OrderedDict([
    ("title", "Public example: GSE243545, idiotype DNA vaccine in lymphoplasmacytic lymphoma"),
    ("citation", "Szymura SJ et al., Nat Commun 2024;15:6874"),
    ("links", [{"label": "GEO GSE243545", "href": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243545"},
               {"label": "Paper (PMC11317512)", "href": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11317512/"}]),
    ("note", "Aggregates computed from the public files by src/helios_study.py: tumor-clone cells by B-cell "
             "receptor, plasma-like and mature B by marker score. Real public data, not synthetic. The populations "
             "are not the authors' clusters."),
])
STUDY_DIR = ROOT / "experiments" / "helios-response-1"

MANIFEST_REQUIRED = ("measurement_id", "patient_id", "intervention", "time_point", "baseline", "cell_population",
                     "cells", "unit")
MANIFEST_OPTIONAL = ("sample_id", "sample_cells", "source")
CANDIDATE_REQUIRED = ("candidate_id", "intervention", "source_gene_or_alteration")
CANDIDATE_OPTIONAL = ("patient_id", "status", "administration_source", "recognition_assay", "recognition_result",
                      "recognition_source")
PROPOSED, ADMINISTERED, UNKNOWN = "proposed", "documented as administered", "unknown"
CANDIDATE_STATUSES = (PROPOSED, ADMINISTERED, UNKNOWN)
STATUS_MEANING = OrderedDict([
    (PROPOSED, "the lab is considering the candidate; the file does not document that it was given"),
    (ADMINISTERED, "a named record documents that the candidate was given; the record is shown as its source"),
    (UNKNOWN, "the file does not say whether the candidate was given"),
])
NOT_INFERRED = "Helios does not infer administration from the number of rows uploaded."
MAX_CANDIDATES = 10
MAX_MEASUREMENTS = 5000
MAX_GENES = 70000
FEW_CELLS = 25                       # fewer cells than this in a population: the value is shown and flagged
UNAVAILABLE = "follow-up unavailable"
CODE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$")
DATE = re.compile(r"\b(\d{4}[-/]\d{1,2}[-/]\d{1,2}|\d{1,2}[-/]\d{1,2}[-/]\d{2,4})\b")
YES, NO = {"yes", "y", "true", "1"}, {"no", "n", "false", "0"}
NO_CONTROL = ("A before/after difference without a control arm does not show that the intervention caused it: "
              "time, sampling and handling change RNA too.")


class GeneResponseRefused(ValueError):
    """An upload or a selection that cannot be shown; the message is for the researcher."""


def read_table(data, name):
    """Rows of a comma- or tab-separated upload as lists of stripped strings."""
    text = data.decode("utf-8-sig", errors="replace") if isinstance(data, (bytes, bytearray)) else str(data)
    first = next((line for line in text.splitlines() if line.strip()), "")
    delimiter = "\t" if first.count("\t") > first.count(",") else ","
    rows = [[c.strip() for c in row] for row in csv.reader(io.StringIO(text), delimiter=delimiter)]
    rows = [row for row in rows if any(row)]
    if len(rows) < 2:
        raise GeneResponseRefused(f"{name}: the file has no data rows")
    return rows


def read_columns(data, name, required, optional):
    """Dict rows of a table that may hold only the named columns."""
    rows = read_table(data, name)
    header = [h.strip().lower() for h in rows[0]]
    if len(set(header)) != len(header):
        raise GeneResponseRefused(f"{name}: a column name is repeated")
    missing = [c for c in required if c not in header]
    if missing:
        raise GeneResponseRefused(f"{name}: missing column(s) {', '.join(missing)}. Required: {', '.join(required)}")
    extra = [c for c in header if c not in required and c not in optional]
    if extra:
        raise GeneResponseRefused(
            f"{name}: unexpected column(s) {', '.join(extra)}. Only these columns are accepted: "
            f"{', '.join(required + optional)}. Remove names, dates, record numbers and any other identifying or "
            f"free-text columns before uploading.")
    out = []
    for n, row in enumerate(rows[1:], start=2):
        if len(row) > len(header) and any(row[len(header):]):
            raise GeneResponseRefused(f"{name}: row {n} has more values than the header has columns")
        out.append({h: (row[i] if i < len(row) else "") for i, h in enumerate(header)})
    return out


def coded(value, what, name, row):
    if not CODE.match(value):
        raise GeneResponseRefused(
            f"{name}: row {row}: {what} '{value[:40]}' is not a coded ID. Use letters, digits, '.', '_' or '-' "
            f"(up to 40 characters), never a name.")
    return value


def label(value, what, name, row, required=True, limit=80):
    if required and not value:
        raise GeneResponseRefused(f"{name}: row {row}: {what} is empty")
    if len(value) > limit:
        raise GeneResponseRefused(f"{name}: row {row}: {what} is longer than {limit} characters")
    if DATE.search(value):
        raise GeneResponseRefused(
            f"{name}: row {row}: {what} looks like a calendar date. Use a relative label such as 'week 12'.")
    return value


def whole(value, what, name, row, minimum=0, blank=False):
    if blank and value == "":
        return None
    try:
        number = int(value)
    except ValueError:
        raise GeneResponseRefused(f"{name}: row {row}: {what} '{value}' is not a whole number") from None
    if number < minimum:
        raise GeneResponseRefused(f"{name}: row {row}: {what} must be at least {minimum}")
    return number


def parse_manifest(data, name="manifest"):
    rows = read_columns(data, name, MANIFEST_REQUIRED, MANIFEST_OPTIONAL)
    if len(rows) > MAX_MEASUREMENTS:
        raise GeneResponseRefused(f"{name}: more than {MAX_MEASUREMENTS} measurements")
    out, seen, slots = [], set(), {}
    for n, row in enumerate(rows, start=2):
        baseline = row["baseline"].lower()
        if baseline not in YES | NO:
            raise GeneResponseRefused(f"{name}: row {n}: baseline must be yes or no")
        m = OrderedDict([
            ("measurement_id", coded(row["measurement_id"], "measurement_id", name, n)),
            ("patient_id", coded(row["patient_id"], "patient_id", name, n)),
            ("intervention", label(row["intervention"], "intervention", name, n)),
            ("time_point", label(row["time_point"], "time_point", name, n, limit=60)),
            ("baseline", baseline in YES),
            ("cell_population", label(row["cell_population"], "cell_population", name, n)),
            ("cells", whole(row["cells"], "cells", name, n)),
            ("unit", label(row["unit"], "unit", name, n, limit=120)),
            ("sample_id", label(row.get("sample_id", ""), "sample_id", name, n, required=False, limit=60) or None),
            ("sample_cells", whole(row.get("sample_cells", ""), "sample_cells", name, n, minimum=1, blank=True)),
            ("source", label(row.get("source", ""), "source", name, n, required=False, limit=160) or None),
        ])
        if m["measurement_id"] in seen:
            raise GeneResponseRefused(f"{name}: measurement_id '{m['measurement_id']}' appears twice")
        seen.add(m["measurement_id"])
        if m["sample_cells"] is not None and m["cells"] > m["sample_cells"]:
            raise GeneResponseRefused(f"{name}: row {n}: cells is larger than sample_cells")
        slot = (m["patient_id"], m["intervention"], m["cell_population"], m["time_point"])
        if slot in slots:
            raise GeneResponseRefused(
                f"{name}: rows {slots[slot]} and {n} are the same patient, intervention, time point and cell "
                f"population. One measurement each, please.")
        slots[slot] = n
        out.append(m)
    units = sorted({m["unit"] for m in out})
    if len(units) > 1:
        raise GeneResponseRefused(
            f"{name}: {len(units)} different units ({'; '.join(u[:40] for u in units[:3])}). A change can only be "
            f"read between values in one unit, so use one unit per upload.")
    baselines = {}
    for m in out:
        if m["baseline"]:
            key = (m["patient_id"], m["intervention"], m["cell_population"])
            if key in baselines:
                raise GeneResponseRefused(
                    f"{name}: patient {key[0]}, {key[1]}, {key[2]} has two baseline measurements "
                    f"({baselines[key]} and {m['measurement_id']})")
            baselines[key] = m["measurement_id"]
    return out


def parse_expression(data, name="expression", measurement_ids=()):
    rows = read_table(data, name)
    header = rows[0]
    columns = header[1:]
    if not columns:
        raise GeneResponseRefused(f"{name}: no measurement columns. The first column holds gene names; every other "
                                  f"column is one measurement_id from the manifest.")
    if len(set(columns)) != len(columns):
        raise GeneResponseRefused(f"{name}: a measurement column is repeated")
    known = set(measurement_ids)
    unknown = [c for c in columns if c not in known]
    if unknown:
        raise GeneResponseRefused(
            f"{name}: {len(unknown)} column(s) are not measurement_ids of the manifest ({', '.join(unknown[:5])}"
            f"{', ...' if len(unknown) > 5 else ''}). Every column after the first must be a measurement_id.")
    if len(rows) - 1 > MAX_GENES:
        raise GeneResponseRefused(f"{name}: more than {MAX_GENES} gene rows")
    genes, values = [], np.full((len(rows) - 1, len(columns)), np.nan)
    for i, row in enumerate(rows[1:]):
        gene = row[0]
        if not gene or len(gene) > 40:
            raise GeneResponseRefused(f"{name}: row {i + 2}: the gene name is empty or longer than 40 characters")
        genes.append(gene)
        for j, cell in enumerate(row[1:len(columns) + 1]):
            if cell == "" or cell.lower() in ("na", "nan"):
                continue
            try:
                number = float(cell)
            except ValueError:
                raise GeneResponseRefused(f"{name}: row {i + 2}, column {columns[j]}: '{cell[:20]}' is not a number") from None
            if not math.isfinite(number):
                raise GeneResponseRefused(f"{name}: row {i + 2}, column {columns[j]}: the value is not finite")
            values[i, j] = number
    seen, repeated = {}, []
    for i, gene in enumerate(genes):                       # a repeated name is kept as its own row: "NAME [2]"
        seen[gene] = seen.get(gene, 0) + 1
        if seen[gene] > 1:
            repeated.append(gene)
            genes[i] = f"{gene} [{seen[gene]}]"
    if len(set(genes)) != len(genes):
        raise GeneResponseRefused(f"{name}: gene names collide after numbering repeats")
    return OrderedDict(genes=genes, index={g: i for i, g in enumerate(genes)}, columns=columns,
                       column={c: j for j, c in enumerate(columns)}, values=values,
                       repeated=sorted(set(repeated)))


def candidate_status(value, name, row):
    """One of the three statuses. An empty cell, or a file with no status column, is 'unknown'."""
    key = re.sub(r"[\s_-]+", " ", value.strip().lower())
    if not key:
        return UNKNOWN
    if key not in CANDIDATE_STATUSES:
        raise GeneResponseRefused(
            f"{name}: row {row}: status '{value[:40]}' is not one of: {', '.join(CANDIDATE_STATUSES)}. "
            f"Leave it empty for unknown.")
    return key


def parse_candidates(data, name="candidates"):
    """Up to ten candidates. Each row's status is read from the file; nothing is concluded from the row count."""
    rows = read_columns(data, name, CANDIDATE_REQUIRED, CANDIDATE_OPTIONAL)
    if len(rows) > MAX_CANDIDATES:
        raise GeneResponseRefused(f"{name}: {len(rows)} candidates. This view takes up to {MAX_CANDIDATES}.")
    out, seen = [], set()
    for n, row in enumerate(rows, start=2):
        c = OrderedDict([
            ("candidate_id", coded(row["candidate_id"], "candidate_id", name, n)),
            ("intervention", label(row["intervention"], "intervention", name, n)),
            ("source_gene_or_alteration", label(row["source_gene_or_alteration"], "source_gene_or_alteration", name, n,
                                                limit=160)),
            ("patient_id", coded(row["patient_id"], "patient_id", name, n) if row.get("patient_id") else None),
            ("status", candidate_status(row.get("status", ""), name, n)),
            ("status_recorded", bool(row.get("status", "").strip())),
        ] + [(k, label(row.get(k, ""), k, name, n, required=False, limit=200) or None)
             for k in ("administration_source", "recognition_assay", "recognition_result", "recognition_source")])
        if c["status"] == ADMINISTERED and not c["administration_source"]:
            raise GeneResponseRefused(
                f"{name}: row {n}: candidate '{c['candidate_id']}' has status '{ADMINISTERED}' but "
                f"administration_source is empty. Name the record that documents it, or set the status to "
                f"'{UNKNOWN}'.")
        if c["status"] != ADMINISTERED and c["administration_source"]:
            raise GeneResponseRefused(
                f"{name}: row {n}: candidate '{c['candidate_id']}' has an administration_source but its status is "
                f"'{c['status']}'. A source belongs to a documented administration: set the status to "
                f"'{ADMINISTERED}' or leave administration_source empty.")
        if c["candidate_id"] in seen:
            raise GeneResponseRefused(f"{name}: candidate_id '{c['candidate_id']}' appears twice")
        seen.add(c["candidate_id"])
        out.append(c)
    return out


def counted(n, one, many):
    return f"{n} {one if n == 1 else many}"


def named(ids):
    """'A', 'A and B', 'A, B and C'."""
    ids = list(ids)
    return ids[0] if len(ids) == 1 else f"{', '.join(ids[:-1])} and {ids[-1]}"


def status_counts(candidates):
    return OrderedDict((s, sum(c["status"] == s for c in candidates)) for s in CANDIDATE_STATUSES)


def status_text(counts):
    """'1 proposed, 2 documented as administered': the statuses present, in a fixed order."""
    return ", ".join(f"{n} {s}" for s, n in counts.items() if n)


def number(x, digits=4):
    return None if x is None or not math.isfinite(float(x)) else round(float(x), digits)


def held_out_summary(directory=STUDY_DIR):
    """What the held-out test on the public study found, from the committed record. None when it is absent."""
    path = Path(directory) / "prediction-result.json"
    if not path.exists():
        return None
    record = json.loads(path.read_text())
    out = OrderedDict([("study", record["study"]), ("status", record["status"]), ("tests", [])])
    names = {"zero_change": "predicting zero change", "cohort_mean_change": "the other patients' mean change",
             "personal_baseline": "a personal model using baseline RNA"}
    for key, t in record["tests"].items():
        if t["status"] != "run":
            out["tests"].append(OrderedDict(test=key, population=t["population"], status=t["status"]))
            continue
        s = t["summary"]
        out["tests"].append(OrderedDict([
            ("test", key), ("population", t["population"]), ("status", "run"),
            ("patients", len(t["patients_evaluable"])), ("genes", t["eligible_genes"]),
            ("lowest_error", names[s["lowest_error"]]),
            ("personal_model_beats_both_baselines", s["personal_model_beats_both_baselines"]),
            ("mean_absolute_error_log2", OrderedDict((names[k], s[k]["mean_absolute_error"]) for k in names)),
        ]))
    out["statement"] = ("Helios makes no prediction for an uploaded patient. In the held-out test on the public "
                        "study, a personal model using baseline RNA did not beat simpler alternatives.")
    return out


class GeneResponseData:
    """The uploads of the gene-response view and what can be read from them. Never fits anything."""

    def __init__(self, study_dir=STUDY_DIR):
        self.study_dir = Path(study_dir)
        self.clear()

    def clear(self):
        self.manifest, self.expression, self.candidates = None, None, None
        self.files, self.example, self.suggested = OrderedDict(), None, None

    # -- uploads -------------------------------------------------------------
    def set_manifest(self, data, name="manifest", record=None):
        manifest = parse_manifest(data, name)
        self.manifest, self.expression = manifest, None            # the expression columns belong to a manifest
        self.files = OrderedDict(manifest=record or {"name": name})
        self.candidates, self.example, self.suggested = None, None, None

    def set_expression(self, data, name="expression", record=None):
        if self.manifest is None:
            raise GeneResponseRefused("Upload the sample manifest first: the expression columns are its measurement_ids.")
        self.expression = parse_expression(data, name, [m["measurement_id"] for m in self.manifest])
        self.files["expression"] = record or {"name": name}

    def set_candidates(self, data, name="candidates", record=None):
        if self.manifest is None:
            raise GeneResponseRefused("Upload the sample manifest first.")
        candidates = parse_candidates(data, name)
        interventions = {m["intervention"] for m in self.manifest}
        unknown = sorted({c["intervention"] for c in candidates} - interventions)
        if unknown:
            raise GeneResponseRefused(
                f"{name}: intervention(s) not in the manifest: {', '.join(unknown[:3])}. List each candidate under "
                f"the manifest intervention it is proposed for or was administered with.")
        self.candidates = candidates
        self.files["candidates"] = record or {"name": name}

    def load_example(self, directory=EXAMPLE_DIR):
        directory = Path(directory)
        self.clear()
        self.set_manifest((directory / "manifest.csv").read_bytes(), "manifest.csv")
        self.set_expression((directory / "expression.csv").read_bytes(), "expression.csv")
        if (directory / "candidates.csv").exists():
            self.set_candidates((directory / "candidates.csv").read_bytes(), "candidates.csv")
        self.example = EXAMPLE_ABOUT
        self.suggested = OrderedDict(patient="LPL-003", population="tumor plasma-like", gene="IGF1")

    # -- what was uploaded -----------------------------------------------------
    def _value(self, measurement, gene):
        e = self.expression
        if e is None or gene not in e["index"] or measurement["measurement_id"] not in e["column"]:
            return None
        return number(e["values"][e["index"][gene], e["column"][measurement["measurement_id"]]])

    def state(self):
        out = OrderedDict([
            ("ready", self.manifest is not None and self.expression is not None),
            ("files", self.files), ("example", self.example), ("suggested", self.suggested),
            ("example_files", [OrderedDict(name=n, about=a, href=f"/gene-response/example/{n}")
                               for n, a in EXAMPLE_FILES.items() if (EXAMPLE_DIR / n).exists()]),
            ("columns", OrderedDict(manifest_required=list(MANIFEST_REQUIRED), manifest_optional=list(MANIFEST_OPTIONAL),
                                    candidates_required=list(CANDIDATE_REQUIRED),
                                    candidates_optional=list(CANDIDATE_OPTIONAL), max_candidates=MAX_CANDIDATES,
                                    candidate_statuses=STATUS_MEANING,
                                    candidate_status_note=(
                                        f"A file with no status, or an empty status cell, loads as '{UNKNOWN}'. "
                                        f"A status of '{ADMINISTERED}' needs an administration_source. "
                                        + NOT_INFERRED))),
            ("few_cells", FEW_CELLS),
            ("held_out_test", held_out_summary(self.study_dir)),
            ("stays_local", "Uploads are read on this machine only. Nothing is fitted, and no lookup is made with them."),
        ])
        if self.manifest is None:
            return out
        m = self.manifest
        patients = list(OrderedDict.fromkeys(x["patient_id"] for x in m))
        paired = [p for p in patients if any(x["patient_id"] == p and not x["baseline"] for x in m)
                  and any(x["patient_id"] == p and x["baseline"] for x in m)]
        out.update([
            ("unit", m[0]["unit"]), ("measurements", len(m)),
            ("patients", patients), ("patients_with_follow_up", paired),
            ("patients_baseline_only", [p for p in patients if p not in paired
                                        and any(x["patient_id"] == p and x["baseline"] for x in m)]),
            ("interventions", list(OrderedDict.fromkeys(x["intervention"] for x in m))),
            ("follow_up_time_points", OrderedDict(
                (i, list(OrderedDict.fromkeys(x["time_point"] for x in m if x["intervention"] == i and not x["baseline"])))
                for i in OrderedDict.fromkeys(x["intervention"] for x in m))),
            ("cell_populations", list(OrderedDict.fromkeys(x["cell_population"] for x in m))),
            ("genes", len(self.expression["genes"]) if self.expression else 0),
            ("repeated_gene_names", OrderedDict(
                count=len(self.expression["repeated"]), examples=self.expression["repeated"][:5],
                note="A gene name that appears on more than one row is kept as separate rows: NAME, NAME [2], ...")
             if self.expression and self.expression["repeated"] else None),
            ("measurements_without_an_expression_column",
             [x["measurement_id"] for x in m if self.expression and x["cells"] > 0
              and x["measurement_id"] not in self.expression["column"]]),
            ("candidates", len(self.candidates) if self.candidates else 0),
            ("candidate_statuses", status_counts(self.candidates) if self.candidates else None),
        ])
        return out

    def genes(self, query="", limit=50):
        if self.expression is None:
            return []
        q = (query or "").strip().upper()
        names = self.expression["genes"]
        starts = [g for g in names if g.upper().startswith(q)]
        if len(starts) < limit and q:
            starts += [g for g in names if q in g.upper() and not g.upper().startswith(q)]
        return sorted(starts[:limit * 4], key=lambda g: (len(g), g))[:limit] if q else names[:limit]

    # -- the view --------------------------------------------------------------
    def _point(self, measurement, gene):
        if measurement is None:
            return None
        value = self._value(measurement, gene) if measurement["cells"] > 0 else None
        if measurement["cells"] == 0:
            status = "no cells of this population in the sample"
        elif value is None:
            status = "no expression value for this gene and measurement"
        else:
            status = "measured"
        share = (number(100 * measurement["cells"] / measurement["sample_cells"], 2)
                 if measurement["sample_cells"] else None)
        return OrderedDict([
            ("measurement_id", measurement["measurement_id"]), ("time_point", measurement["time_point"]),
            ("value", value), ("status", status), ("cells", measurement["cells"]),
            ("few_cells", 0 < measurement["cells"] < FEW_CELLS),
            ("sample_id", measurement["sample_id"]), ("sample_cells", measurement["sample_cells"]),
            ("share_of_sample_percent", share), ("source", measurement["source"]),
        ])

    def _pair(self, patient, intervention, time_point, population, gene):
        rows = [m for m in self.manifest if m["patient_id"] == patient and m["intervention"] == intervention
                and m["cell_population"] == population]
        baseline = next((m for m in rows if m["baseline"]), None)
        follow = next((m for m in rows if not m["baseline"] and m["time_point"] == time_point), None)
        if baseline is None and follow is None:
            return None
        b, f = self._point(baseline, gene), self._point(follow, gene)
        both = b is not None and f is not None and b["value"] is not None and f["value"] is not None
        change = number(f["value"] - b["value"]) if both else None
        if f is None:
            follow_status = UNAVAILABLE
        elif f["value"] is None:
            follow_status = f["status"]
        else:
            follow_status = "measured"
        shares = b is not None and f is not None and b["share_of_sample_percent"] is not None and \
            f["share_of_sample_percent"] is not None
        return OrderedDict([
            ("patient_id", patient),
            ("rna", OrderedDict([
                ("baseline", b), ("follow_up", f), ("follow_up_status", follow_status),
                ("baseline_status", "baseline unavailable" if b is None else b["status"]),
                ("signed_change", change),
                ("direction", None if change is None else "up" if change > 0 else "down" if change < 0 else "no change"),
                ("few_cells", bool((b and b["few_cells"]) or (f and f["few_cells"]))),
            ])),
            ("composition", OrderedDict([
                ("baseline_percent", b["share_of_sample_percent"] if b else None),
                ("follow_up_percent", f["share_of_sample_percent"] if f else None),
                ("change_points", number(f["share_of_sample_percent"] - b["share_of_sample_percent"], 2) if shares else None),
                ("baseline_cells", [b["cells"], b["sample_cells"]] if b else None),
                ("follow_up_cells", [f["cells"], f["sample_cells"]] if f else None),
            ])),
        ])

    def _observed(self, pair, selection, unit):
        """What was measured for one patient, as attached to a documented administration."""
        rna = pair["rna"] if pair else None
        b, f = (rna["baseline"], rna["follow_up"]) if rna else (None, None)
        return OrderedDict([
            ("gene", selection["gene"]), ("cell_population", selection["cell_population"]), ("unit", unit),
            ("baseline_time_point", b["time_point"] if b else None), ("baseline", b["value"] if b else None),
            ("follow_up_time_point", f["time_point"] if f else selection["time_point"]),
            ("follow_up", f["value"] if f else None),
            ("follow_up_status", rna["follow_up_status"] if rna else UNAVAILABLE),
            ("signed_change", rna["signed_change"] if rna else None),
            ("direction", rna["direction"] if rna else None),
        ])

    def _candidates(self, selection, pairs, unit):
        """The candidates listed for the selection, by recorded status. Only a candidate whose status is
        'documented as administered' can have an RNA observation attached, and the number of rows decides nothing."""
        patient, intervention, scope = selection["patient"], selection["intervention"], selection["scope"]
        if not self.candidates:
            return OrderedDict(supplied=False, statement="No candidate table was uploaded. The RNA observations belong "
                                                         "to the intervention as named in the manifest.")
        mine = [c for c in self.candidates if c["intervention"] == intervention
                and (scope == "all" or c["patient_id"] in (None, patient))]
        counts = status_counts(mine)
        by_patient = OrderedDict((p["patient_id"], p) for p in pairs)
        if scope == "one":
            by_patient.setdefault(patient, None)
        administrations = []
        for p, pair in by_patient.items():
            given = [c for c in mine if c["status"] == ADMINISTERED and c["patient_id"] in (None, p)]
            if not given:
                continue
            ids = [c["candidate_id"] for c in given]
            administrations.append(OrderedDict([
                ("patient_id", p), ("candidates", ids), ("regimen", " + ".join(ids)),
                ("kind", "one candidate" if len(ids) == 1 else f"regimen of {len(ids)} candidates administered together"),
                ("observed_for", f"the documented administration of {ids[0]}" if len(ids) == 1
                 else f"the regimen as a whole ({' + '.join(ids)})"),
                ("sources", [OrderedDict(candidate_id=c["candidate_id"], administration_source=c["administration_source"])
                             for c in given]),
                ("observed", self._observed(pair, selection, unit)),
            ]))
        no_status = not any(c["status_recorded"] for c in mine)
        out = OrderedDict([
            ("supplied", True), ("intervention", intervention), ("status_counts", counts),
            ("status_recorded_in_file", not no_status), ("statuses", STATUS_MEANING),
        ])
        d, pr, u = counts[ADMINISTERED], counts[PROPOSED], counts[UNKNOWN]
        given = [c for c in mine if c["status"] == ADMINISTERED]
        link = {}
        where = "this intervention" if scope == "all" else "this patient and intervention"
        listed = f"{counted(len(mine), 'candidate is', 'candidates are')} listed for {where}: {status_text(counts)}."
        legacy = " No status is recorded in this file, so every candidate loads as unknown." if no_status else ""
        proposed_apart = (f" The {counted(pr, 'proposed candidate is', 'proposed candidates are')} not part of it."
                          if pr else "")
        follow_up = scope == "all" or (pairs and pairs[0]["rna"]["follow_up"] is not None)
        if not mine:
            out["attached_to"] = "the intervention"
            out["statement"] = "No candidate is listed for this patient and intervention."
        elif scope == "all":
            together = any(len(a["candidates"]) > 1 for a in administrations)
            regimens = {tuple(a["candidates"]) for a in administrations}
            out["attached_to"] = "the intervention as a whole"
            out["statement"] = (
                f"{listed} Across patients the RNA observations describe the intervention as given, not any one "
                f"candidate."
                + (f" No candidate is documented as administered. {NOT_INFERRED}" if not d else
                   " At least one patient has several candidates documented as administered together; the observed "
                   "gene change is shown for each patient's regimen as a whole." if together else
                   " The same candidate is documented as administered to each of these patients."
                   if len(regimens) == 1 and len(administrations) > 1 else
                   " Each documented administration is of a different candidate, so a pattern across patients "
                   "cannot be assigned to one candidate.")
                + legacy)
        elif not follow_up:
            out["attached_to"] = "nothing yet"
            out["statement"] = (
                f"{listed} No follow-up measurement is available for this patient and population, so there is no "
                f"response to attach to any candidate. The baseline value was measured before the intervention."
                + legacy)
            link = {c["candidate_id"]: "nothing to attach: no follow-up measurement" for c in mine}
        elif not d:
            out["attached_to"] = "the intervention"
            out["statement"] = (
                f"{listed} {'It is not' if len(mine) == 1 else 'None is'} documented as administered. {NOT_INFERRED} "
                f"The RNA observation belongs to the intervention as named in the manifest and is not attached to "
                f"{'this candidate' if len(mine) == 1 else 'any candidate'}." + legacy)
        elif d == 1 and not u:
            only = given[0]
            out["attached_to"] = "the one candidate documented as administered"
            out["linked_candidate"] = only["candidate_id"]
            out["statement"] = (
                f"{listed} {only['candidate_id']} is documented as administered (source: "
                f"{only['administration_source']}). The RNA observation is attached to that documented "
                f"administration.{proposed_apart} {NO_CONTROL}")
            link[only["candidate_id"]] = "attached: the one candidate documented as administered"
        elif d == 1:
            only = given[0]
            out["attached_to"] = "the intervention"
            out["statement"] = (
                f"{listed} {only['candidate_id']} is documented as administered (source: "
                f"{only['administration_source']}). {counted(u, 'other candidate has', 'other candidates have')} "
                f"unknown status, so Helios cannot tell whether {only['candidate_id']} was given alone and does not "
                f"link the RNA observation to it individually.{proposed_apart} {NO_CONTROL}")
        else:
            out["attached_to"] = "the regimen as a whole"
            out["statement"] = (
                f"{listed} {named(c['candidate_id'] for c in given)} are documented as administered together under "
                f"this intervention. The experiment cannot tell their effects apart, so the observed gene change is "
                f"shown for the regimen as a whole and is not linked to any single candidate."
                + (f" {counted(u, 'other candidate has', 'other candidates have')} unknown status and may or may not "
                   f"have been part of the regimen." if u else "")
                + f"{proposed_apart} {NO_CONTROL}")
            link = {c["candidate_id"]: "part of the regimen as a whole; not linked individually" for c in given}
        fallback = {PROPOSED: "not attached: proposed, not documented as administered",
                    UNKNOWN: "not attached: administration status unknown",
                    ADMINISTERED: "documented as administered; not linked individually"}
        out["rows"] = [OrderedDict([
            ("candidate_id", c["candidate_id"]), ("patient_id", c["patient_id"]),
            ("source_gene_or_alteration", c["source_gene_or_alteration"]),
            ("status", c["status"]), ("administration_source", c["administration_source"]),
            ("recognition_assay", c["recognition_assay"]), ("recognition_result", c["recognition_result"]),
            ("recognition_source", c["recognition_source"]),
            ("recognition", "measured (as supplied by the lab)" if c["recognition_result"] else "none supplied"),
            ("link", link.get(c["candidate_id"], fallback[c["status"]])),
        ]) for c in mine]
        out["administrations"] = administrations
        out["administrations_heading"] = "Observed gene change, by documented administration"
        return out

    def view(self, patient=None, intervention=None, time_point=None, population=None, gene=None, scope="one"):
        if self.manifest is None or self.expression is None:
            raise GeneResponseRefused("Upload a sample manifest and a gene-expression file first.")
        state = self.state()
        scope = scope if scope in ("one", "all") else "one"
        intervention = intervention or state["interventions"][0]
        if intervention not in state["interventions"]:
            raise GeneResponseRefused(f"No intervention '{intervention}' in the manifest")
        population = population or state["cell_populations"][0]
        if population not in state["cell_populations"]:
            raise GeneResponseRefused(f"No cell population '{population}' in the manifest")
        gene = (gene or self.expression["genes"][0]).strip()
        if gene not in self.expression["index"]:
            match = [g for g in self.expression["genes"] if g.upper() == gene.upper()]
            if not match:
                raise GeneResponseRefused(f"Gene '{gene[:40]}' is not in the uploaded expression file")
            gene = match[0]
        times = state["follow_up_time_points"][intervention]
        time_point = time_point or (times[0] if times else None)
        if time_point is not None and time_point not in times:
            raise GeneResponseRefused(f"No follow-up time point '{time_point}' for {intervention}")
        with_intervention = [p for p in state["patients"]
                             if any(m["patient_id"] == p and m["intervention"] == intervention for m in self.manifest)]
        patient = patient or with_intervention[0]
        if patient not in with_intervention:
            raise GeneResponseRefused(f"Patient '{patient}' has no measurement for {intervention}")
        pairs = [self._pair(p, intervention, time_point, population, gene) for p in
                 (with_intervention if scope == "all" else [patient])]
        pairs = [p for p in pairs if p is not None]
        out = OrderedDict([
            ("selection", OrderedDict(patient=patient, intervention=intervention, time_point=time_point,
                                      cell_population=population, gene=gene, scope=scope)),
            ("unit", state["unit"]), ("few_cells", FEW_CELLS),
            ("kind", "measured"), ("prediction", None),
            ("statement", "Measured values only. Helios makes no prediction here and no treatment recommendation."),
            ("pairs", pairs),
        ])
        if scope == "all":
            changes = [p["rna"]["signed_change"] for p in pairs if p["rna"]["signed_change"] is not None]
            sound = [p["rna"]["signed_change"] for p in pairs if p["rna"]["signed_change"] is not None
                     and not p["rna"]["few_cells"]]
            out["summary"] = OrderedDict([
                ("patients_listed", len(pairs)), ("patients_with_both_values", len(changes)),
                ("patients_with_both_values_and_enough_cells", len(sound)),
                ("up", sum(c > 0 for c in changes)), ("down", sum(c < 0 for c in changes)),
                ("median_signed_change", number(float(np.median(changes))) if changes else None),
                ("follow_up_unavailable", [p["patient_id"] for p in pairs
                                           if p["rna"]["follow_up_status"] == UNAVAILABLE]),
                ("note", "Counts of patients, each counted once. No test is run: with this few patients a count is "
                         "all that can be read."),
            ])
        out["composition_note"] = (
            "Composition is the share of the sample's cells that fall in this population. It is counted from cells, "
            "not RNA. A gene can look changed in a mixed population only because the mix of cell types changed, so "
            "the two are shown apart.")
        out["candidates"] = self._candidates(out["selection"], pairs, state["unit"])
        out["caution"] = NO_CONTROL
        out["example"] = self.example
        out["held_out_test"] = state["held_out_test"]
        return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("example", help="the state of the public example")
    view = sub.add_parser("view", help="one view; with no files, of the public example")
    view.add_argument("files", nargs="*", help="MANIFEST EXPRESSION")
    view.add_argument("--candidates")
    for key in ("patient", "intervention", "time-point", "population", "gene"):
        view.add_argument(f"--{key}")
    view.add_argument("--scope", choices=("one", "all"), default="one")
    args = parser.parse_args()
    data = GeneResponseData()
    try:
        if args.command == "example" or not args.files:
            data.load_example()
        else:
            if len(args.files) != 2:
                raise GeneResponseRefused("Give two files: MANIFEST EXPRESSION")
            data.set_manifest(Path(args.files[0]).read_bytes(), Path(args.files[0]).name)
            data.set_expression(Path(args.files[1]).read_bytes(), Path(args.files[1]).name)
            if args.candidates:
                data.set_candidates(Path(args.candidates).read_bytes(), Path(args.candidates).name)
        if args.command == "example":
            out = data.state()
        else:
            out = data.view(args.patient, args.intervention, args.time_point, args.population, args.gene, args.scope)
    except GeneResponseRefused as error:
        raise SystemExit(str(error)) from None
    print(json.dumps(out, indent=1, allow_nan=False))


if __name__ == "__main__":
    main()
