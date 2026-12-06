"""Gene response: measured RNA of one gene in one cell population, before and after an intervention.

The researcher uploads a coded sample manifest and a gene-expression table (one column per measurement), and
optionally a table of up to ten lab-supplied vaccine candidates. The view shows what was measured: the paired
values, their unit, the signed change, cell counts and source. It never fits a model and predicts nothing.
A change in how many cells a population has (composition) is reported apart from a change in RNA inside it.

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
    ("gene-ids.csv", "stable-identifier crosswalk: gene symbol to Ensembl gene id"),
    ("candidates.csv", "vaccine candidates: one idiotype per patient, with the published T-cell evidence"),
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
CANDIDATE_OPTIONAL = ("patient_id", "recognition_assay", "recognition_result", "recognition_source")
GENE_ID_REQUIRED = ("gene", "stable_id")
GENE_ID_OPTIONAL = ("id_source",)
MAX_CANDIDATES = 10
MAX_MEASUREMENTS = 5000
MAX_GENES = 70000
FEW_CELLS = 25                       # fewer cells than this in a population: the value is shown and flagged
CHANGED_GENES = 50                   # how many changed genes the ranked "which genes changed" list returns by default
UNAVAILABLE = "follow-up unavailable"
CODE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,39}$")
DATE = re.compile(r"\b(\d{4}[-/]\d{1,2}[-/]\d{1,2}|\d{1,2}[-/]\d{1,2}[-/]\d{2,4})\b")
YES, NO = {"yes", "y", "true", "1"}, {"no", "n", "false", "0"}
NO_CONTROL = ("A before/after difference without a control arm does not show that the intervention caused it: "
              "time, sampling and handling change RNA too.")
COMPOSITION_NOTE = ("Composition is the share of the sample's cells that fall in this population. It is counted from "
                    "cells, not RNA. A gene can look changed in a mixed population only because the mix of cell types "
                    "changed, so the two are shown apart.")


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


def parse_candidates(data, name="candidates"):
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
        ] + [(k, label(row.get(k, ""), k, name, n, required=False, limit=200) or None)
             for k in ("recognition_assay", "recognition_result", "recognition_source")])
        if c["candidate_id"] in seen:
            raise GeneResponseRefused(f"{name}: candidate_id '{c['candidate_id']}' appears twice")
        seen.add(c["candidate_id"])
        out.append(c)
    return out


def parse_gene_ids(data, name="gene-ids", genes=None):
    """Optional crosswalk from a gene name to a stable identifier (Ensembl gene id, or another public id).
    Only public identifiers belong here; it carries no measurements. Returns {gene: {stable_id, id_source}}."""
    rows = read_columns(data, name, GENE_ID_REQUIRED, GENE_ID_OPTIONAL)
    if len(rows) > MAX_GENES:
        raise GeneResponseRefused(f"{name}: more than {MAX_GENES} rows")
    known = set(genes) if genes is not None else None
    out = OrderedDict()
    for n, row in enumerate(rows, start=2):
        gene = row["gene"].strip()
        if not gene or len(gene) > 40:
            raise GeneResponseRefused(f"{name}: row {n}: the gene is empty or longer than 40 characters")
        stable = coded(row["stable_id"].strip(), "stable_id", name, n)
        if gene in out:
            raise GeneResponseRefused(f"{name}: gene '{gene}' appears twice")
        out[gene] = OrderedDict(stable_id=stable,
                                id_source=label(row.get("id_source", ""), "id_source", name, n,
                                                required=False, limit=120) or None)
    if known is not None:
        unknown = [g for g in out if g not in known]
        if unknown:
            raise GeneResponseRefused(
                f"{name}: {len(unknown)} gene(s) are not in the expression file ({', '.join(unknown[:5])}"
                f"{', ...' if len(unknown) > 5 else ''}). The crosswalk names genes of the uploaded expression table.")
    return out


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


def forecast_table(directory=STUDY_DIR):
    """The forecast that each cell population's held-out test supports, keyed by population name. A forecast is
    offered only where the held-out test ran, and it is the predictor that won there: predicting no change. Its
    uncertainty is that predictor's own held-out mean absolute error. None of this is per gene; the same band
    applies to every gene of the population, because no predictor beat no-change gene by gene."""
    path = Path(directory) / "prediction-result.json"
    if not path.exists():
        return {}
    record = json.loads(path.read_text())
    names = {"zero_change": "predicting no change", "cohort_mean_change": "the other patients' mean change",
             "personal_baseline": "a personal model from baseline RNA"}
    table = OrderedDict()
    for key, t in record["tests"].items():
        if t["status"] != "run":
            continue
        s = t["summary"]
        table[t["population"]] = OrderedDict([
            ("available", True),
            ("predicted_signed_change", 0.0),
            ("method", "no change (the most accurate of three predictors in the held-out test)"),
            ("typical_absolute_error_log2", s["zero_change"]["mean_absolute_error"]),
            ("beats_no_change", s["personal_model_beats_both_baselines"]),
            ("evidence", OrderedDict([
                ("study", record["study"]), ("status", record["status"]), ("test", key),
                ("population", t["population"]), ("patients", len(t["patients_evaluable"])),
                ("eligible_genes", t["eligible_genes"]),
                ("mean_absolute_error_log2", OrderedDict((names[k], s[k]["mean_absolute_error"]) for k in names)),
                ("reading", s["reading"]),
            ])),
            ("note", "Forecast = no change, for every gene of this population. In the held-out test a personal model "
                     "from baseline RNA did not beat it, so no gene-specific forecast is offered. The band is that "
                     "predictor's held-out mean absolute error, in log2 units."),
        ])
    return table


def noise_thresholds(directory=STUDY_DIR):
    """The held-out study's per-patient noise threshold, keyed by (population, patient): the larger of 0.5 log2 and
    the 95th percentile of the difference between two random halves of that patient's baseline cells."""
    path = Path(directory) / "prediction-result.json"
    if not path.exists():
        return {}
    record = json.loads(path.read_text())
    return {(t["population"], patient): row["noise_threshold"]
            for t in record["tests"].values() if t["status"] == "run" for patient, row in t["patients"].items()}


class GeneResponseData:
    """The uploads of the gene-response view and what can be read from them. Never fits anything."""

    def __init__(self, study_dir=STUDY_DIR):
        self.study_dir = Path(study_dir)
        self.clear()

    def clear(self):
        self.manifest, self.expression, self.candidates, self.gene_ids = None, None, None, None
        self.files, self.example, self.suggested = OrderedDict(), None, None

    # -- uploads -------------------------------------------------------------
    def set_manifest(self, data, name="manifest", record=None):
        manifest = parse_manifest(data, name)
        self.manifest, self.expression = manifest, None            # the expression columns belong to a manifest
        self.files = OrderedDict(manifest=record or {"name": name})
        self.candidates, self.gene_ids, self.example, self.suggested = None, None, None, None

    def set_expression(self, data, name="expression", record=None):
        if self.manifest is None:
            raise GeneResponseRefused("Upload the sample manifest first: the expression columns are its measurement_ids.")
        self.expression = parse_expression(data, name, [m["measurement_id"] for m in self.manifest])
        self.files["expression"] = record or {"name": name}
        self.gene_ids = None                                       # a stable-id crosswalk names this file's genes

    def set_gene_ids(self, data, name="gene-ids", record=None):
        if self.expression is None:
            raise GeneResponseRefused("Upload the gene-expression file first: the crosswalk names its genes.")
        self.gene_ids = parse_gene_ids(data, name, set(self.expression["genes"]))
        self.files["gene_ids"] = record or {"name": name}

    def set_candidates(self, data, name="candidates", record=None):
        if self.manifest is None:
            raise GeneResponseRefused("Upload the sample manifest first.")
        candidates = parse_candidates(data, name)
        interventions = {m["intervention"] for m in self.manifest}
        unknown = sorted({c["intervention"] for c in candidates} - interventions)
        if unknown:
            raise GeneResponseRefused(
                f"{name}: intervention(s) not in the manifest: {', '.join(unknown[:3])}. A candidate is listed under "
                f"the intervention that delivered it.")
        self.candidates = candidates
        self.files["candidates"] = record or {"name": name}

    def load_example(self, directory=EXAMPLE_DIR):
        directory = Path(directory)
        self.clear()
        self.set_manifest((directory / "manifest.csv").read_bytes(), "manifest.csv")
        self.set_expression((directory / "expression.csv").read_bytes(), "expression.csv")
        if (directory / "gene-ids.csv").exists():
            self.set_gene_ids((directory / "gene-ids.csv").read_bytes(), "gene-ids.csv")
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

    def _stable_id(self, gene):
        hit = self.gene_ids.get(gene) if self.gene_ids else None
        return OrderedDict(stable_id=hit["stable_id"], id_source=hit["id_source"]) if hit else None

    def _forecast(self, population):
        table = forecast_table(self.study_dir)
        if population in table:
            return table[population]
        return OrderedDict([
            ("available", False),
            ("reason", "No held-out test covers this cell population, so Helios offers no forecast for it."),
            ("tested_populations", list(table)),
        ])

    def state(self):
        out = OrderedDict([
            ("ready", self.manifest is not None and self.expression is not None),
            ("files", self.files), ("example", self.example), ("suggested", self.suggested),
            ("example_files", [OrderedDict(name=n, about=a, href=f"/gene-response/example/{n}")
                               for n, a in EXAMPLE_FILES.items() if (EXAMPLE_DIR / n).exists()]),
            ("columns", OrderedDict(manifest_required=list(MANIFEST_REQUIRED), manifest_optional=list(MANIFEST_OPTIONAL),
                                    candidates_required=list(CANDIDATE_REQUIRED),
                                    candidates_optional=list(CANDIDATE_OPTIONAL), max_candidates=MAX_CANDIDATES)),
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
            ("stable_ids", OrderedDict(
                available=self.gene_ids is not None,
                genes_with_a_stable_id=sum(1 for g in self.expression["genes"] if g in self.gene_ids)
                if (self.expression and self.gene_ids) else 0,
                source=next(iter({v["id_source"] for v in self.gene_ids.values() if v["id_source"]}), None)
                if self.gene_ids else None)),
            ("forecast_populations", list(forecast_table(self.study_dir))),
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

    def _candidates(self, patient, intervention, scope):
        if not self.candidates:
            return OrderedDict(supplied=False, statement="No candidate table was uploaded. The RNA observations belong "
                                                         "to the intervention as named in the manifest.")
        mine = [c for c in self.candidates if c["intervention"] == intervention
                and (scope == "all" or c["patient_id"] in (None, patient))]
        rows = [OrderedDict([
            ("candidate_id", c["candidate_id"]), ("patient_id", c["patient_id"]),
            ("source_gene_or_alteration", c["source_gene_or_alteration"]),
            ("recognition_assay", c["recognition_assay"]), ("recognition_result", c["recognition_result"]),
            ("recognition_source", c["recognition_source"]),
            ("recognition", "measured (as supplied by the lab)" if c["recognition_result"] else "none supplied"),
        ]) for c in mine]
        out = OrderedDict(supplied=True, intervention=intervention, rows=rows)
        if scope == "all":
            per_patient = {}
            for c in mine:
                per_patient.setdefault(c["patient_id"], []).append(c["candidate_id"])
            together = any(len(v) > 1 for v in per_patient.values()) or (None in per_patient and len(mine) > 1)
            out["attached_to"] = "the vaccine as a whole"
            out["statement"] = (
                "Across patients the RNA observations describe the vaccine as given, not any one candidate."
                + (" Several candidates were given together to at least one patient." if together else
                   " Each patient received a different candidate, so a pattern across patients cannot be assigned "
                   "to one candidate."))
        elif not mine:
            out["attached_to"] = "the intervention"
            out["statement"] = "No candidate is listed for this patient and intervention."
        elif len(mine) == 1:
            out["attached_to"] = "the one candidate this intervention delivered"
            out["linked_candidate"] = mine[0]["candidate_id"]
            out["statement"] = (
                f"This intervention delivered one candidate to this patient ({mine[0]['candidate_id']}), so the RNA "
                f"observation is the observation for that candidate's vaccine. " + NO_CONTROL)
        else:
            out["attached_to"] = "the vaccine as a whole"
            out["statement"] = (
                f"{len(mine)} candidates were given together. The experiment cannot tell their effects apart, so the "
                f"RNA observation belongs to the vaccine as a whole and is not linked to any single candidate. "
                + NO_CONTROL)
        return out

    def _resolve(self, patient, intervention, time_point, population, scope="one"):
        """Normalise and validate a selection, with no gene. Returns the state and the resolved fields."""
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
        times = state["follow_up_time_points"][intervention]
        time_point = time_point or (times[0] if times else None)
        if time_point is not None and time_point not in times:
            raise GeneResponseRefused(f"No follow-up time point '{time_point}' for {intervention}")
        with_intervention = [p for p in state["patients"]
                             if any(m["patient_id"] == p and m["intervention"] == intervention for m in self.manifest)]
        patient = patient or with_intervention[0]
        if patient not in with_intervention:
            raise GeneResponseRefused(f"Patient '{patient}' has no measurement for {intervention}")
        return state, scope, patient, intervention, time_point, population, with_intervention

    def _resolve_gene(self, gene):
        gene = (gene or self.expression["genes"][0]).strip()
        if gene not in self.expression["index"]:
            match = [g for g in self.expression["genes"] if g.upper() == gene.upper()]
            if not match:
                raise GeneResponseRefused(f"Gene '{gene[:40]}' is not in the uploaded expression file")
            gene = match[0]
        return gene

    def changed_genes(self, patient=None, intervention=None, time_point=None, population=None,
                      limit=CHANGED_GENES, min_abs_change=0.0):
        """Which genes changed, for one patient and cell population: every evaluable gene (a gene with a measured
        baseline value in this population), ranked by the size of its signed change. Baseline-only genes are listed
        as detected or not. The forecast is per population, not per gene, and the composition is kept separate."""
        state, _, patient, intervention, time_point, population, _ = self._resolve(
            patient, intervention, time_point, population, "one")
        limit = max(1, min(int(limit), MAX_GENES))
        e, m = self.expression, self.manifest
        rows = [x for x in m if x["patient_id"] == patient and x["intervention"] == intervention
                and x["cell_population"] == population]
        base = next((x for x in rows if x["baseline"]), None)
        follow = next((x for x in rows if not x["baseline"] and x["time_point"] == time_point), None)
        meta = self._pair(patient, intervention, time_point, population, e["genes"][0]) if (base or follow) else None
        bcol = e["column"].get(base["measurement_id"]) if base and base["cells"] > 0 else None
        fcol = e["column"].get(follow["measurement_id"]) if follow and follow["cells"] > 0 else None
        bvals = e["values"][:, bcol] if bcol is not None else None
        fvals = e["values"][:, fcol] if fcol is not None else None
        threshold = noise_thresholds(self.study_dir).get((population, patient)) if self.example else None
        genes, changed, detected, up, down, above = [], 0, 0, 0, 0, 0
        for i, name in enumerate(e["genes"]):
            bval = number(bvals[i]) if bvals is not None and math.isfinite(bvals[i]) else None
            fval = number(fvals[i]) if fvals is not None and math.isfinite(fvals[i]) else None
            if bval is None:
                continue                                          # evaluable means a measured baseline value
            change = number(fval - bval) if fval is not None else None
            sid = self._stable_id(name)
            row = OrderedDict([
                ("gene", name), ("stable_id", sid["stable_id"] if sid else None),
                ("id_source", sid["id_source"] if sid else None),
                ("baseline", bval), ("follow_up", fval), ("signed_change", change),
                ("direction", None if change is None else "up" if change > 0 else "down" if change < 0 else "no change"),
                ("detected_at_baseline", bval > 0),
                ("above_noise", None if change is None or threshold is None else abs(change) >= threshold),
            ])
            if change is None:
                detected += 1
            else:
                changed += 1
                up += change > 0
                down += change < 0
                above += bool(row["above_noise"])
            genes.append(row)
        has_change = fcol is not None
        if has_change:
            ranked = sorted(genes, key=lambda r: (-abs(r["signed_change"]), r["gene"]))
            if min_abs_change > 0:
                ranked = [r for r in ranked if abs(r["signed_change"]) >= min_abs_change]
        else:
            ranked = sorted(genes, key=lambda r: (-r["baseline"], r["gene"]))
        out = OrderedDict([
            ("selection", OrderedDict(patient=patient, intervention=intervention, time_point=time_point,
                                      cell_population=population, scope="one")),
            ("unit", state["unit"]), ("few_cells", FEW_CELLS),
            ("kind", "measured"),
            ("follow_up_available", has_change),
            ("baseline", meta["rna"]["baseline"] if meta else None),
            ("follow_up", meta["rna"]["follow_up"] if meta else None),
            ("follow_up_status", meta["rna"]["follow_up_status"] if meta else "no measurement for this selection"),
            ("composition", meta["composition"] if meta else None),
            ("composition_note", COMPOSITION_NOTE),
            ("forecast", self._forecast(population)),
            ("noise", OrderedDict([
                ("available", True), ("threshold", threshold), ("genes_above", above if has_change else None),
                ("basis", "This patient's noise threshold in the held-out study: the larger of 0.5 log2 and the 95th "
                          "percentile of the difference between two random halves of the baseline cells."),
            ]) if threshold is not None else OrderedDict([
                ("available", False),
                ("reason", "No noise estimate exists for this patient and population, so the list is ranked by size "
                           "and no gene is called changed. A replicate or split-sample measurement would give one."),
            ])),
            ("evaluable_genes", len(genes)),
            ("genes_with_both_values", changed),
            ("up", up), ("down", down), ("baseline_only_genes", detected),
            ("ranked_by", "size of the signed change" if has_change else "baseline value (no follow-up to compare)"),
            ("returned", min(limit, len(ranked))), ("total_ranked", len(ranked)),
            ("genes", ranked[:limit]),
            ("statement", "Measured values only, one row per gene. The forecast is per population, not per gene; "
                          "the composition change is shown apart from the RNA change. No treatment recommendation."),
            ("caution", NO_CONTROL),
            ("stable_id_source", state["stable_ids"]["source"]),
            ("example", self.example),
        ])
        return out

    def view(self, patient=None, intervention=None, time_point=None, population=None, gene=None, scope="one"):
        state, scope, patient, intervention, time_point, population, with_intervention = self._resolve(
            patient, intervention, time_point, population, scope)
        gene = self._resolve_gene(gene)
        pairs = [self._pair(p, intervention, time_point, population, gene) for p in
                 (with_intervention if scope == "all" else [patient])]
        pairs = [p for p in pairs if p is not None]
        sid = self._stable_id(gene)
        out = OrderedDict([
            ("selection", OrderedDict(patient=patient, intervention=intervention, time_point=time_point,
                                      cell_population=population, gene=gene, scope=scope)),
            ("gene_stable_id", sid["stable_id"] if sid else None),
            ("gene_id_source", sid["id_source"] if sid else None),
            ("unit", state["unit"]), ("few_cells", FEW_CELLS),
            ("kind", "measured"), ("prediction", None),
            ("forecast", self._forecast(population)),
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
        out["composition_note"] = COMPOSITION_NOTE
        out["candidates"] = self._candidates(patient, intervention, scope)
        if scope == "one" and out["candidates"].get("rows") and (not pairs or pairs[0]["rna"]["follow_up"] is None):
            out["candidates"].pop("linked_candidate", None)       # nothing was measured after the candidate was given
            out["candidates"]["attached_to"] = "nothing yet"
            out["candidates"]["statement"] = (
                "No follow-up measurement is available for this patient and population, so there is no response to "
                "attach to any candidate. The baseline value was measured before the intervention.")
        out["caution"] = NO_CONTROL
        out["example"] = self.example
        out["held_out_test"] = state["held_out_test"]
        return out


def _load(args):
    data = GeneResponseData()
    if args.command == "example" or not getattr(args, "files", None):
        data.load_example()
        return data
    if len(args.files) != 2:
        raise GeneResponseRefused("Give two files: MANIFEST EXPRESSION")
    data.set_manifest(Path(args.files[0]).read_bytes(), Path(args.files[0]).name)
    data.set_expression(Path(args.files[1]).read_bytes(), Path(args.files[1]).name)
    if getattr(args, "gene_ids", None):
        data.set_gene_ids(Path(args.gene_ids).read_bytes(), Path(args.gene_ids).name)
    if getattr(args, "candidates", None):
        data.set_candidates(Path(args.candidates).read_bytes(), Path(args.candidates).name)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("example", help="the state of the public example")
    for command, helptext in (("view", "one gene; with no files, the public example"),
                              ("changed", "every evaluable gene for one patient and population, ranked by change")):
        p = sub.add_parser(command, help=helptext)
        p.add_argument("files", nargs="*", help="MANIFEST EXPRESSION")
        p.add_argument("--candidates")
        p.add_argument("--gene-ids")
        for key in ("patient", "intervention", "time-point", "population"):
            p.add_argument(f"--{key}")
        if command == "view":
            p.add_argument("--gene")
            p.add_argument("--scope", choices=("one", "all"), default="one")
        else:
            p.add_argument("--limit", type=int, default=CHANGED_GENES)
            p.add_argument("--min-change", type=float, default=0.0)
    args = parser.parse_args()
    try:
        data = _load(args)
        if args.command == "example":
            out = data.state()
        elif args.command == "view":
            out = data.view(args.patient, args.intervention, args.time_point, args.population, args.gene, args.scope)
        else:
            out = data.changed_genes(args.patient, args.intervention, args.time_point, args.population,
                                     args.limit, args.min_change)
    except GeneResponseRefused as error:
        raise SystemExit(str(error)) from None
    print(json.dumps(out, indent=1, allow_nan=False))


if __name__ == "__main__":
    main()
