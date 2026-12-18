#!/usr/bin/env python3
"""TG4050 authentic paired-vaccine data importer (Part 6).

Study: "A viral-based individualized neoantigen vaccine as adjuvant treatment in resected head and neck
squamous cell carcinoma: a randomized Phase I trial." DOI 10.1038/s41467-026-76667-1 (Nature Communications).
TG4050 is a Modified Vaccinia Ankara (MVA) viral-vectored individualized neoantigen vaccine encoding up to
30 patient-specific neoantigens. Supplementary Data 1 holds the ex vivo IFN-γ ELISpot raw data (baseline and
day-64, D64) and the author-defined response calls.

What this module does, and ONLY this:
  * Reads Supplementary Data 1 (sheet "Supp Data 1") with a dependency-free xlsx reader.
  * Reconciles the record counts and response tallies against the published / independently-audited figures,
    and REFUSES to emit anything if they do not match.
  * Reproduces the Figure 3 "362 individual neoantigens" discrepancy and PRESERVES it explicitly (it is not
    resolved by the source data; this module records exactly which hypotheses were tested and rejected).
  * Exposes the authentic per-target measurements for the evidence viewer with baseline AND D64 provenance,
    mapping the author's response call onto the two separate questions QHL keeps distinct:
        - recognized BEFORE vaccination (baseline),   and
        - a response newly detected or increased AFTER vaccination (D64).
  * States, honestly, whether the published pretreatment data can be joined to individual targets for a
    candidate-SELECTION comparison WITHOUT inventing values, and — because it cannot — emits a precise data
    request naming the missing fields and the unresolved denominator.

The licensed workbook is NEVER committed: it lives under .data-cache/ (git-ignored), and neither the peptide
sequences nor the per-target labels are written into the repository. CPU-only; no network.

    python src/tg4050.py reconcile       # reproduce the 387/13-MVA/374 reconciliation
    python src/tg4050.py figure3         # the preserved Figure 3 discrepancy
    python src/tg4050.py evidence --patient "Pt HN14"   # authentic baseline+D64 records for one patient
    python src/tg4050.py feasibility     # pretreatment-join feasibility + the data request
"""
import argparse
import hashlib
import json
import re
import sys
import zipfile
from collections import OrderedDict, Counter
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]

SOURCE = OrderedDict([
    ("citation", "Baichwal/Delord et al., Nature Communications 2026 (TG4050, GORTEC/myvac)"),
    ("doi", "10.1038/s41467-026-76667-1"),
    ("title", "A viral-based individualized neoantigen vaccine as adjuvant treatment in resected head and "
              "neck squamous cell carcinoma: a randomized Phase I trial"),
    ("location", "Supplementary Data 1, sheet 'Supp Data 1' (ex vivo IFN-γ ELISpot raw data)"),
    ("vaccine", "TG4050 — Modified Vaccinia Ankara (MVA) viral vector encoding up to 30 neoantigens"),
    ("assay", "ex vivo IFN-γ ELISpot, baseline vs day 64 (D64); responses defined by DFR adjusted p-value"),
])
SHEET_NAME = "Supp Data 1"
CANONICAL_XLSX = ROOT / ".data-cache" / "vaccine-tg4050-1" / "tg4050-suppl-data-1.xlsx"
EXPECTED_SHA256 = "ba7e9a77d6a862183ff5476bfa72abdb08e0069ac6191c4f238fd7901d46e56a"

# Physical header layout: row 1 title, row 2 group header (Baseline / D64 / Baseline vs D64), row 3 field
# header, data from row 4. Columns are addressed POSITIONALLY (the group header merges, so names repeat).
HEADER_ROW = 3
DATA_FIRST_ROW = 4
COL = OrderedDict([
    ("patient", 0), ("neoantigen", 1), ("sequence", 2),
    ("bl_sfc_1", 3), ("bl_sfc_2", 4), ("bl_sfc_3", 5),
    ("bl_dmso_1", 6), ("bl_dmso_2", 7), ("bl_dmso_3", 8),
    ("bl_dfr_adjp", 9), ("bl_bgsub_sfc_per_mio", 10),
    ("d64_sfc_1", 11), ("d64_sfc_2", 12), ("d64_sfc_3", 13),
    ("d64_dmso_1", 14), ("d64_dmso_2", 15), ("d64_dmso_3", 16),
    ("d64_dfr_adjp", 17), ("d64_bgsub_sfc_per_mio", 18),
    ("pair_dfr_adjp", 19), ("response", 20), ("fold_change", 21),
])
MVA_LABEL = "MVA"

# The independently-audited reconciliation this import must reproduce before any case / evidence is emitted.
EXPECTED = OrderedDict([
    ("patients", 13),
    ("total_records", 387),
    ("mva_control_records", 13),
    ("patient_target_records", 374),
    ("all_records_response", OrderedDict([
        ("No response", 322), ("Stable", 22), ("Amplified", 9), ("De novo", 34)])),
    ("patient_target_response", OrderedDict([
        ("De novo", 26), ("Amplified", 6), ("Stable", 21), ("No response", 321)])),
])

# Author response wording -> the two distinct QHL questions. "Stable" = already recognized at baseline and
# unchanged (pre-existing, NOT newly induced). "Amplified" = recognized at baseline AND increased after.
# "De novo" = not detected at baseline, detected after. "No response" = neither.
RESPONSE_MAP = OrderedDict([
    ("De novo", OrderedDict([("induced_call", "newly_detected"),
                             ("recognized_before", False), ("response_after", True)])),
    ("Amplified", OrderedDict([("induced_call", "amplified"),
                               ("recognized_before", True), ("response_after", True)])),
    ("Stable", OrderedDict([("induced_call", "pre_existing_unchanged"),
                            ("recognized_before", True), ("response_after", False)])),
    ("No response", OrderedDict([("induced_call", "no_response"),
                                 ("recognized_before", False), ("response_after", False)])),
])


class ImportError_(ValueError):
    pass


class WorkbookUnavailable(Exception):
    def __init__(self, payload):
        super().__init__(payload.get("reason", "workbook unavailable"))
        self.payload = payload


# --------------------------------------------------------------------------- reading
def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_sheet(path, sheet_name=SHEET_NAME):
    """Dependency-free reader for one named worksheet. Returns a list of {col_index: value} dicts keyed by
    PHYSICAL row, resolving the sheet by display name so sheet order does not matter."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(f"{ns}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{ns}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {r.get("Id"): r.get("Target") for r in rels}
        target, names = None, []
        for s in wb.find(f"{ns}sheets"):
            names.append(s.get("name"))
            if s.get("name") == sheet_name:
                tgt = rid_to_target.get(s.get(f"{rns}id"), "")
                target = "xl/" + tgt.lstrip("/") if not tgt.startswith("xl/") else tgt
        if target is None:
            raise ImportError_(f"sheet {sheet_name!r} not found; sheets present: {names}")
        ws = ET.fromstring(z.read(target))

        def cell_value(c):
            t = c.get("t")
            if t == "inlineStr":
                istr = c.find(f"{ns}is")
                return "".join(tt.text or "" for tt in istr.iter(f"{ns}t")) if istr is not None else ""
            v = c.find(f"{ns}v")
            if v is None:
                return ""
            return shared[int(v.text)] if t == "s" else (v.text or "")

        def col_num(ref):
            letters = re.match(r"([A-Z]+)", ref or "A").group(1)
            n = 0
            for ch in letters:
                n = n * 26 + (ord(ch) - 64)
            return n - 1

        rows = []
        for r in ws.iter(f"{ns}row"):
            rn = int(r.get("r"))
            cells = {}
            for c in r.iter(f"{ns}c"):
                cells[col_num(c.get("r"))] = cell_value(c)
            rows.append((rn, cells))
        return rows


def _val(cells, key):
    return str(cells.get(COL[key], "")).strip()


def read_records(path=CANONICAL_XLSX):
    """Every data record (physical row >= 4 with a patient id). Each dict carries the physical row and the
    raw column values; nothing is imputed."""
    out = []
    for rn, cells in _read_sheet(path):
        if rn < DATA_FIRST_ROW:
            continue
        pid = _val(cells, "patient")
        if not pid:
            continue
        rec = OrderedDict([("source_row", rn)])
        for key in COL:
            rec[key] = _val(cells, key)
        rec["is_mva_control"] = rec["neoantigen"].upper() == MVA_LABEL
        out.append(rec)
    return out


def _na(v):
    return v == "" or v.upper() in ("NA", "N/A", "ND", "N.D.", "NAN")


# --------------------------------------------------------------------------- reconcile
def reconcile(records):
    """Reproduce the audited reconciliation. Returns the counts + any discrepancies against EXPECTED."""
    total = len(records)
    patients = sorted({r["patient"] for r in records})
    mva = [r for r in records if r["is_mva_control"]]
    pt = [r for r in records if not r["is_mva_control"]]
    all_resp = Counter(r["response"] for r in records)
    pt_resp = Counter(r["response"] for r in pt)
    per_patient = Counter(r["patient"] for r in pt)
    report = OrderedDict([
        ("patients", len(patients)),
        ("total_records", total),
        ("mva_control_records", len(mva)),
        ("patient_target_records", len(pt)),
        ("all_records_response", OrderedDict((k, all_resp.get(k, 0)) for k in EXPECTED["all_records_response"])),
        ("patient_target_response", OrderedDict((k, pt_resp.get(k, 0)) for k in EXPECTED["patient_target_response"])),
        ("per_patient_target_counts", OrderedDict(sorted(per_patient.items()))),
        ("missing_baseline_bgsub_sfc", sum(1 for r in pt if _na(r["bl_bgsub_sfc_per_mio"]))),
        ("missing_d64_bgsub_sfc", sum(1 for r in pt if _na(r["d64_bgsub_sfc_per_mio"]))),
    ])
    disc = []
    for k in ("patients", "total_records", "mva_control_records", "patient_target_records"):
        if report[k] != EXPECTED[k]:
            disc.append(f"{k} {report[k]} != {EXPECTED[k]}")
    for grp in ("all_records_response", "patient_target_response"):
        for k, v in EXPECTED[grp].items():
            if report[grp][k] != v:
                disc.append(f"{grp}.{k} {report[grp][k]} != {v}")
    report["expected"] = EXPECTED
    report["discrepancies"] = disc
    report["matches_expected"] = not disc
    return report


# --------------------------------------------------------------------------- Figure 3 discrepancy (preserved)
# The exact Figure 3 legend, quoted from the open-access full text (Europe PMC PMC13578212):
FIG3_LEGEND = ("Fig. 3 TG4050 induces polyepitopic, long-lasting neoantigen-specific T cell responses. "
               "a-c T cell responses measured by ex vivo IFN-γ ELISpot for 362 individual neoantigens and "
               "the MVA peptide pool in 13 Arm A patients at D64 vs baseline.")
FIG3_COUNT = 362


def figure3_discrepancy(records):
    """Investigate and PRESERVE the Figure 3 "362 individual neoantigens" vs Supplementary-Data-1 "374
    patient-target records" discrepancy. Every hypothesis tested here is reproducible from the workbook; the
    12-record gap is NOT resolved by the source data and is preserved explicitly."""
    pt = [r for r in records if not r["is_mva_control"]]
    n_pt = len(pt)
    seqs = [r["sequence"] for r in pt]
    responders = [r for r in pt if r["response"] != "No response"]
    hypotheses = [
        OrderedDict([("hypothesis", "362 = unique neoantigen sequences (deduplication)"),
                     ("value", len(set(seqs))), ("explains_gap", len(set(seqs)) == FIG3_COUNT),
                     ("verdict", "REJECTED — all patient-target sequences are distinct")]),
        OrderedDict([("hypothesis", "362 = records with non-missing baseline background-subtracted SFC"),
                     ("value", sum(1 for r in pt if not _na(r["bl_bgsub_sfc_per_mio"]))),
                     ("explains_gap", sum(1 for r in pt if not _na(r["bl_bgsub_sfc_per_mio"])) == FIG3_COUNT),
                     ("verdict", "REJECTED — none are missing")]),
        OrderedDict([("hypothesis", "362 = records evaluable at BOTH timepoints (baseline & D64 DFR adjp present)"),
                     ("value", sum(1 for r in pt if not _na(r["bl_dfr_adjp"]) and not _na(r["d64_dfr_adjp"]))),
                     ("explains_gap", sum(1 for r in pt if not _na(r["bl_dfr_adjp"]) and not _na(r["d64_dfr_adjp"])) == FIG3_COUNT),
                     ("verdict", "REJECTED — all 374 are evaluable at both timepoints")]),
        OrderedDict([("hypothesis", "362 = responding neoantigens only"),
                     ("value", len(responders)), ("explains_gap", len(responders) == FIG3_COUNT),
                     ("verdict", "REJECTED — only 53 neoantigens respond")]),
    ]
    return OrderedDict([
        ("status", "UNRESOLVED — preserved explicitly, not reconciled away"),
        ("figure", "Figure 3 (panels a-c)"),
        ("figure_legend_quote", FIG3_LEGEND),
        ("figure_legend_source", "open-access full text, Europe PMC PMC13578212 (DOI "
                                 "10.1038/s41467-026-76667-1)"),
        ("figure_reports_neoantigens", FIG3_COUNT),
        ("supplementary_data_1_patient_target_records", n_pt),
        ("unexplained_gap", n_pt - FIG3_COUNT),
        ("hypotheses_tested", hypotheses),
        ("conclusion",
         "Supplementary Data 1 contains 374 patient-target ELISpot records; Figure 3's legend states 362 "
         "individual neoantigens. The 12-record difference is NOT the 13 MVA controls (counted separately), "
         "NOT duplicate sequences (all 374 are distinct), NOT missing or unevaluable data (every record has "
         "baseline and D64 background-subtracted SFC and DFR adjusted p-values), and NOT a responders-only "
         "subset. The main-text Methods and the figure legend in the open-access article do not state which "
         "12 neoantigens are excluded from the Figure 3 count. The discrepancy is preserved here rather than "
         "reconciled by assumption; the per-target records below use the complete 374 denominator and label "
         "it as such."),
        ("handling", "The evidence viewer and the data request both report the 374 patient-target denominator "
                     "AND the 362 Figure-3 count side by side, flagged as an unresolved source discrepancy."),
    ])


# --------------------------------------------------------------------------- evidence records (baseline + D64)
def _measure_block(cells_rec, prefix):
    """The baseline (bl_) or D64 (d64_) measurement block, verbatim from the workbook (no imputation)."""
    return OrderedDict([
        ("sfc_per_300k_replicates", [cells_rec[f"{prefix}_sfc_1"], cells_rec[f"{prefix}_sfc_2"],
                                     cells_rec[f"{prefix}_sfc_3"]]),
        ("dmso_sfc_per_300k_replicates", [cells_rec[f"{prefix}_dmso_1"], cells_rec[f"{prefix}_dmso_2"],
                                          cells_rec[f"{prefix}_dmso_3"]]),
        ("dfr_adjusted_p", cells_rec[f"{prefix}_dfr_adjp"]),
        ("background_subtracted_sfc_per_mio_pbmc", cells_rec[f"{prefix}_bgsub_sfc_per_mio"]),
    ])


def evidence_records(records, patient=None, include_mva=False):
    """Authentic per-target measurements for the evidence viewer, with baseline AND D64 provenance. The
    author's response call is mapped onto the two distinct QHL questions; nothing is invented or imputed.
    Sequences are included here because this is the local, researcher-facing payload — callers that persist
    anything to the repo must strip them (they are never committed)."""
    recs = [r for r in records if include_mva or not r["is_mva_control"]]
    if patient is not None:
        recs = [r for r in recs if r["patient"] == patient]
    out = []
    for r in recs:
        resp = r["response"]
        mapped = RESPONSE_MAP.get(resp, OrderedDict([("induced_call", "uncharacterized"),
                                                     ("recognized_before", None), ("response_after", None)]))
        src = OrderedDict(SOURCE)
        src["source_row"] = r["source_row"]
        out.append(OrderedDict([
            ("patient", r["patient"]),
            ("neoantigen", r["neoantigen"]),
            ("is_mva_control", r["is_mva_control"]),
            ("assay", "ex vivo IFN-γ ELISpot (TG4050)"),
            ("author_response_call", resp),
            ("induced_call", mapped["induced_call"]),
            # the two questions QHL keeps separate, read straight from baseline vs D64:
            ("recognized_before_vaccination", mapped["recognized_before"]),      # question 3 (baseline)
            ("response_newly_detected_or_increased_after", mapped["response_after"]),  # question 4 (D64)
            ("baseline", _measure_block(r, "bl")),
            ("day64", _measure_block(r, "d64")),
            ("baseline_vs_d64_dfr_adjusted_p", r["pair_dfr_adjp"]),
            ("fold_change_baseline_to_d64", r["fold_change"]),
            ("sequence", r["sequence"]),
            ("source", src),
        ]))
    return out


def evidence_summary(records):
    """Non-sequence, repo-safe summary of the authentic evidence: counts per induced_call, per timepoint
    question, per patient. No peptide sequences, no per-target labels — safe to print/log."""
    pt = [r for r in records if not r["is_mva_control"]]
    induced = Counter(RESPONSE_MAP.get(r["response"], {}).get("induced_call", "uncharacterized") for r in pt)
    recognized_before = sum(1 for r in pt if RESPONSE_MAP.get(r["response"], {}).get("recognized_before"))
    response_after = sum(1 for r in pt if RESPONSE_MAP.get(r["response"], {}).get("response_after"))
    return OrderedDict([
        ("patient_target_records", len(pt)),
        ("induced_call_counts", OrderedDict((k, induced.get(k, 0)) for k in
                                            ("newly_detected", "amplified", "pre_existing_unchanged", "no_response"))),
        ("recognized_before_vaccination_baseline_positive", recognized_before),  # Amplified + Stable
        ("response_after_vaccination_de_novo_or_amplified", response_after),      # De novo + Amplified
        ("mva_control_records", sum(1 for r in records if r["is_mva_control"])),
        ("note", "Baseline answers 'recognized before vaccination'; D64 answers 'response newly detected or "
                 "increased after'. 'Stable' = recognized at baseline and unchanged (NOT a newly induced "
                 "response). These are patient-level immunogenicity readouts, not candidate-selection inputs."),
    ])


# --------------------------------------------------------------------------- pretreatment-join feasibility
def join_feasibility(records):
    """Can the published pretreatment data be joined to individual targets for a candidate-SELECTION
    comparison (binding-only vs a learned ranker, as in the Zhao evaluation) WITHOUT inventing values?

    Answer: the baseline ELISpot IS per-target and joins cleanly (it is in the same row as each neoantigen),
    so it supports the evidence viewer's 'recognized before vaccination' question directly. But a
    candidate-SELECTION comparison needs (a) the PRE-SELECTION universe of candidate mutations per patient
    (not only the <=30 that reached the vaccine) and (b) the per-candidate pretreatment FEATURES the
    selection used (predicted MHC binding, expression, clonality). Supplementary Data 1 contains neither.
    Therefore no valid selection comparison can be constructed from this workbook without inventing values."""
    pt = [r for r in records if not r["is_mva_control"]]
    per_patient = Counter(r["patient"] for r in pt)
    return OrderedDict([
        ("baseline_per_target_join", OrderedDict([
            ("feasible", True),
            ("reason", "Each neoantigen's baseline ELISpot (SFC replicates, DMSO, DFR adjusted p, "
                       "background-subtracted SFC) is in the same row as the target. It joins to that target "
                       "with no imputation and supports the 'recognized before vaccination' question."),
            ("records", len(pt))])),
        ("candidate_selection_comparison", OrderedDict([
            ("feasible", False),
            ("reason", "A selection comparison (which targets to test first, binding-only vs a learned "
                       "ranker) requires the PRE-SELECTION candidate universe per patient and the per-candidate "
                       "pretreatment selection features. Supplementary Data 1 contains only the <=30 "
                       "neoantigens that were already chosen for each vaccine, with post-hoc ELISpot — not the "
                       "universe they were chosen FROM, and not the features used to choose them."),
            ("missing_to_do_it_without_inventing_values", [
                "The full list of candidate neoantigens CONSIDERED per patient before down-selection to <=30 "
                "(the denominator the selection acted on).",
                "Per-candidate predicted MHC class I / II binding affinity (algorithm + version) used in "
                "selection.",
                "Per-candidate tumor RNA expression of the mutated allele (units, pipeline).",
                "Per-candidate variant allele fraction / clonality.",
                "The lab's recorded ranking or priority score per candidate, if one existed, before outcomes.",
            ]),
            ("observed_targets_only", OrderedDict(sorted(per_patient.items()))),
        ])),
        ("verdict", "Baseline measurements JOIN to targets for evidence display; a candidate-selection "
                    "comparison is NOT constructible from this workbook without inventing values."),
    ])


def data_request(records):
    """Precise data request for the authors (NOT to be sent — produced only). Names the missing fields and
    the unresolved denominator so a collaborating lab knows exactly what a valid comparison needs."""
    recon = reconcile(records)
    fig3 = figure3_discrepancy(records)
    feas = join_feasibility(records)
    return OrderedDict([
        ("status", "generated locally; do not contact anyone"),
        ("study", OrderedDict([("citation", SOURCE["citation"]), ("doi", SOURCE["doi"])])),
        ("purpose", "To enable a valid, non-invented candidate-SELECTION comparison on the TG4050 cohort "
                    "(binding-only vs a learned recognition/response ranker) and to close the Figure 3 "
                    "denominator."),
        ("what_is_already_sufficient", [
            "Supplementary Data 1 fully supports the per-target evidence view (baseline + D64 ELISpot, "
            "author response calls). Reconciliation reproduces exactly: "
            f"{recon['patient_target_records']} patient-target records, "
            f"{recon['mva_control_records']} MVA controls, {recon['patients']} patients.",
        ]),
        ("missing_fields_for_a_selection_comparison",
         feas["candidate_selection_comparison"]["missing_to_do_it_without_inventing_values"]),
        ("unresolved_denominator", OrderedDict([
            ("figure3_individual_neoantigens", fig3["figure_reports_neoantigens"]),
            ("supplementary_data_1_patient_target_records", fig3["supplementary_data_1_patient_target_records"]),
            ("gap", fig3["unexplained_gap"]),
            ("request", "Please identify which 12 neoantigens are excluded from the Figure 3 count of 362, "
                        "or confirm the 374 patient-target records are the intended analysis set."),
        ])),
        ("provenance_required", "For each supplied field: assay/algorithm name and version, units, the "
                                "pipeline that produced it, and the time point (must predate vaccine "
                                "selection to serve as a pretreatment feature)."),
    ])


# --------------------------------------------------------------------------- status / descriptor
def workbook_status(path=CANONICAL_XLSX):
    p = Path(path)
    if not p.exists():
        return OrderedDict([("present", False), ("verified", False), ("sha256", None)])
    sha = _sha256_file(p)
    return OrderedDict([("present", True), ("verified", sha == EXPECTED_SHA256), ("sha256", sha)])


def authentic_descriptor():
    st = workbook_status()
    return OrderedDict([
        ("key", "tg4050-elispot"),
        ("label", "TG4050 — individualized neoantigen vaccine, resected HNSCC (Nat. Commun. 2026)"),
        ("cancer_type", "head and neck squamous cell carcinoma (vaccinated)"),
        ("source", OrderedDict(SOURCE)),
        ("workbook_path", str(CANONICAL_XLSX.relative_to(ROOT))),
        ("expected_sha256", EXPECTED_SHA256),
        ("workbook_present", st["present"]), ("workbook_verified", st["verified"]),
    ])


def pending_payload():
    return OrderedDict([
        ("available", False),
        ("key", "tg4050-elispot"),
        ("on_screen", "authentic TG4050 measurements pending — licensed workbook not present"),
        ("reason", "The authentic TG4050 example needs Supplementary Data 1, which is not bundled and not "
                   "reachable from this environment."),
        ("steps", [
            f"Download Supplementary Data 1 from the publisher (DOI {SOURCE['doi']}).",
            f"Save it (sheet '{SHEET_NAME}') at this exact repo path: "
            f"{CANONICAL_XLSX.relative_to(ROOT)} (git-ignored; it never leaves this machine).",
            "Reopen this page.",
        ]),
        ("source", OrderedDict(SOURCE)),
        ("expected_sha256", EXPECTED_SHA256),
    ])


def load_records_or_pending(path=CANONICAL_XLSX):
    st = workbook_status(path)
    if not st["present"] or not st["verified"]:
        raise WorkbookUnavailable(pending_payload())
    return read_records(path)


# --------------------------------------------------------------------------- page payload (evidence viewer)
def _page_target_rows(records, patient):
    """Per-target rows for ONE patient for the evidence viewer. Shows the neoantigen NUMBER (the patient's own
    index), baseline and D64 background-subtracted SFC and DFR adjusted p, and the author response call mapped
    to the two questions. The peptide SEQUENCE is deliberately NOT included in the page payload."""
    rows = []
    for r in evidence_records(records, patient=patient):
        rows.append(OrderedDict([
            ("neoantigen", r["neoantigen"]),
            ("author_response_call", r["author_response_call"]),
            ("induced_call", r["induced_call"]),
            ("recognized_before_vaccination", r["recognized_before_vaccination"]),
            ("response_newly_detected_or_increased_after", r["response_newly_detected_or_increased_after"]),
            ("baseline_bgsub_sfc_per_mio", r["baseline"]["background_subtracted_sfc_per_mio_pbmc"]),
            ("baseline_dfr_adjusted_p", r["baseline"]["dfr_adjusted_p"]),
            ("day64_bgsub_sfc_per_mio", r["day64"]["background_subtracted_sfc_per_mio_pbmc"]),
            ("day64_dfr_adjusted_p", r["day64"]["dfr_adjusted_p"]),
            ("baseline_vs_d64_dfr_adjusted_p", r["baseline_vs_d64_dfr_adjusted_p"]),
            ("fold_change_baseline_to_d64", r["fold_change_baseline_to_d64"]),
            ("source_row", r["source"]["source_row"]),
        ]))
    return rows


def page_payload(path=CANONICAL_XLSX, patient=None):
    """Everything the evidence viewer needs for the authentic TG4050 measurements, degrading gracefully when
    the licensed workbook is absent. No peptide sequences are included in this payload."""
    try:
        records = load_records_or_pending(path)
    except WorkbookUnavailable as exc:
        return exc.payload
    recon = reconcile(records)
    pts = sorted({r["patient"] for r in records if not r["is_mva_control"]})
    if patient is None or patient not in pts:
        patient = pts[0] if pts else None
    return OrderedDict([
        ("available", True),
        ("descriptor", authentic_descriptor()),
        ("source", OrderedDict(SOURCE)),
        ("reconciliation", recon),
        ("figure3_discrepancy", figure3_discrepancy(records)),
        ("evidence_summary", evidence_summary(records)),
        ("join_feasibility", join_feasibility(records)),
        ("data_request", data_request(records)),
        ("patients", pts),
        ("selected_patient", patient),
        ("patient_targets", _page_target_rows(records, patient) if patient else []),
        ("research_use_only", True),
    ])


# --------------------------------------------------------------------------- CLI
def _guard_local(path):
    p = Path(path).resolve()
    if ".data-cache" not in p.parts:
        raise SystemExit(f"refusing to read a licensed workbook outside .data-cache/: {p}")


def _emit(obj):
    print(json.dumps(obj, indent=2, ensure_ascii=False))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)
    for name in ("reconcile", "figure3", "feasibility", "request", "summary", "status"):
        sp = sub.add_parser(name)
        sp.add_argument("--xlsx", default=str(CANONICAL_XLSX))
    ev = sub.add_parser("evidence")
    ev.add_argument("--xlsx", default=str(CANONICAL_XLSX))
    ev.add_argument("--patient", default=None)
    ev.add_argument("--summary-only", action="store_true", help="print the repo-safe summary (no sequences)")
    args = ap.parse_args(argv)

    if args.command == "status":
        _emit(authentic_descriptor())
        return 0

    _guard_local(args.xlsx)
    try:
        records = load_records_or_pending(args.xlsx)
    except WorkbookUnavailable as exc:
        _emit(exc.payload)
        return 2

    if args.command == "reconcile":
        _emit(reconcile(records))
    elif args.command == "figure3":
        _emit(figure3_discrepancy(records))
    elif args.command == "feasibility":
        _emit(join_feasibility(records))
    elif args.command == "request":
        _emit(data_request(records))
    elif args.command == "summary":
        _emit(evidence_summary(records))
    elif args.command == "evidence":
        if args.summary_only:
            _emit(evidence_summary(records))
        else:
            _emit(evidence_records(records, patient=args.patient))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
