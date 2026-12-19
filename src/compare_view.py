"""One comparison path for the workspace: a drug, two cell models at one dose, measured and predicted, source, literature.

The Compare tab reads what is already on this machine and fits nothing:

- viability, from the current workspace session (a researcher's upload, the synthetic example, or the published
  GDSC2 experiment after its official archive has been imported), with the four frozen viability models;
- RNA-defined cycling fraction, from the Tahoe-100M cell-state view (the local import, or the committed examples
  in a fresh clone), with the held-out cell-state models;
- what the literature measured: the published association and source values of the GDSC2 example, or the
  frozen literature corpus's records for the compound, and the local ChEMBL index where it has been built.

Each endpoint keeps its own unit and its own models. A viability model is never shown against a cycling
measurement and a cell-state model never against a viability measurement. Synthetic inputs and the synthetic
demonstration model are flagged in every response. Nothing here makes a request off this machine.
"""

from __future__ import annotations

import json
import re
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MECHANISM_VERIFICATION = ROOT / "experiments" / "mechanism-check-1" / "mechanism_verification.json"
REPEATABILITY = ROOT / "experiments" / "tahoe-cell-state-1" / "plate-repeatability.json"
COMPARE_DIR = ROOT / "examples" / "compare"
CELL_MODELS = ("M0_no_change", "M1_drug_dose", "M2_drug_dose_composition", "M2b_slope")
VIABILITY_MODELS = ("E0_dose_median", "E1_tissue", "E2_expression", "E2_scaled")

ENDPOINTS = OrderedDict(
    viability=OrderedDict(
        key="viability", name="Viability",
        measured_unit="log2(viability / vehicle) on the same plate",
        difference_unit="log2 units",
        what=("Signal of the treated wells relative to the same plate's vehicle (DMSO) wells, on a log2 scale: 0 is "
              "no change, −1 is half the vehicle signal."),
        models_note=("Viability models E0 to scaled E2 predict a log2 fold change in viability in the PRISM five-day "
                     "pooled assay. The measured assay may differ, so compare the A − B differences rather than "
                     "absolute values. No cell-state model is shown on this endpoint.")),
    cycling=OrderedDict(
        key="cycling", name="RNA-defined cycling fraction",
        measured_unit="percentage points (pp): share of cells scored S or G2/M, treated minus same-plate DMSO",
        difference_unit="pp",
        what=("Share of single cells whose RNA scores as S or G2/M phase (Tirosh et al. 2016 signature), treated "
              "minus the same plate's DMSO wells of the same line. An RNA-derived state estimate, not a direct "
              "cell-cycle measurement and not viability."),
        models_note=("Cell-state models predict this change in pp, held out: each prediction was made with the "
                     "condition's own plate and its own cell line removed from training. No viability model is "
                     "shown on this endpoint.")),
)
SYNTHETIC_INPUTS = ("SYNTHETIC EXAMPLE: Helios generated these measurements, samples and expression values to show the "
                    "file formats. They come from no experiment and describe no real cell.")
SYNTHETIC_MODEL = ("SYNTHETIC MODEL: the demonstration checkpoint has random weights and was fitted to no data. Its "
                   "numbers are not predictions. It is used only for viability predictions on uploads and the "
                   "synthetic example; measurements, the published GDSC2 experiment and the Tahoe-100M cell-state "
                   "predictions do not use it.")
CHEMBL_COMMANDS = ["python src/chembl_index.py fetch", "python src/chembl_index.py build"]


class CompareRefused(ValueError):
    pass


def norm(name):
    """Name key for matching one compound across sources: case, spacing and a trailing salt in brackets ignored."""
    text = re.sub(r"\s*\([^()]*\)\s*$", "", str(name or "")).casefold()
    return re.sub(r"[\s_\-]+", " ", text).strip()


def _float(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def dose_label(concentration, unit, exposure=None):
    value, u = _float(concentration), str(unit or "")
    if value is None:
        text = f"{concentration} {u}".strip()
    elif u.casefold() in ("um", "µm", "μm"):
        text = f"{value:.3g} µM" + (f" ({value * 1000:.3g} nM)" if value < 0.1 else "")
    else:
        text = f"{value:.3g} {u}"
    return text + (f" · {exposure}" if exposure else "")


def _load_json(path):
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


# ---------------------------------------------------------------------------
# Drugs on this machine
# ---------------------------------------------------------------------------
def _session_kind(state):
    if state.get("published"):
        return "published"
    if state.get("example"):
        return "synthetic"
    return "upload"


def _session_source(state):
    kind = _session_kind(state)
    if kind == "published":
        p = state["published"]
        return f"GDSC2 release 8.5, published ({'imported on this machine' if p.get('imported') else 'archive not imported yet'})"
    if kind == "synthetic":
        return "SYNTHETIC example"
    return "your upload"


def _record_for(state, compound):
    folded = str(compound).casefold()
    for record in state.get("plate_compounds", []):
        names = record.get("aliases") or [record.get("label")]
        if any(str(a).casefold() == folded for a in names):
            return record
    return None


def _session_drugs(state):
    out = OrderedDict()
    for group in state.get("groups", []):
        record = _record_for(state, group["compound"]) or {}
        names = [group["compound"]] + [n for c in record.get("catalog", []) for n in c.get("names", [])]
        key = norm(group["compound"])
        entry = out.setdefault(key, OrderedDict(names=names, record=record, groups=[]))
        entry["groups"].append(group)
    return out


def _session_cells(state, group):
    conditions = {c["condition_id"]: c for c in state.get("conditions", [])}
    samples = {s["sample_code"]: s for s in state.get("samples", [])}
    cells = []
    for cid in group["members"]:
        c = conditions[cid]
        meta = samples.get(c["sample"], {})
        measured = bool(c.get("measured") and c["measured"].get("viability"))
        predicted = any(c["predicted"].get(m, {}).get("status") == "predicted" for m in VIABILITY_MODELS)
        kind = c.get("sample_type") or c.get("sample_type_as_uploaded") or "not in the sample metadata"
        cells.append(OrderedDict(
            id=c["sample"], label=f"{c['sample']} · {kind}{' · ' + c['tissue'] if c.get('tissue') else ''}",
            sample_type=kind, measured=measured, predicted=predicted,
            supported_domain=meta.get("model_evidence") == "supported"))
    return cells


def _exposure_label(state, group):
    """The exposure as the plate map records it; the published plates' recorded four days stay 'as recorded'."""
    if state.get("published"):
        days = state["published"]["q1"]["assay"]["exposure"].get("recorded", {}).get("value_days")
        if days:
            return f"{days} d as recorded"
    return f"{group['exposure_h']} h" if group.get("exposure_h") else None


def options(state, cell_state, literature=None):
    """Every drug with a measurement or a measurable layout on this machine, by endpoint."""
    drugs = OrderedDict()
    kind, source = _session_kind(state), _session_source(state)
    for key, entry in _session_drugs(state).items():
        record = entry["record"]
        doses = [OrderedDict(id=g["group_id"], label=dose_label(g["concentration"], g["unit"],
                                                               _exposure_label(state, g)),
                             cells=len(g["members"])) for g in entry["groups"]]
        drugs[key] = OrderedDict(
            id=key, label=entry["names"][0], names=sorted(set(entry["names"])),
            synthetic=kind == "synthetic", session=kind,
            structure_status=record.get("status"),
            endpoints=[OrderedDict(endpoint="viability", source=source, doses=doses)])
    cs = cell_state.options()
    tahoe_source = ("Tahoe-100M, this machine's import" if cs["source"] == "local" else
                    "Tahoe-100M, committed examples" if cs["source"] == "example" else None)
    by_drug = OrderedDict()
    for c in cs["conditions"]:
        by_drug.setdefault(c["drug"], OrderedDict()).setdefault(c["dose_uM"], []).append(c)
    for drug, doses in sorted(by_drug.items(), key=lambda kv: kv[0].casefold()):
        # A Tahoe name joins a session drug of the same name (salt in brackets ignored); otherwise it keeps its own
        # entry, so two release names that differ only by a salt are never merged with each other.
        key = norm(drug)
        if not (key in drugs and drugs[key]["session"] and
                all(e["endpoint"] != "cycling" for e in drugs[key]["endpoints"])):
            key = drug.casefold()
        endpoint = OrderedDict(endpoint="cycling", source=tahoe_source, name=drug, doses=[
            OrderedDict(id=str(d), label=dose_label(d, "uM", "24 h"), cells=len(rows),
                        supported=sum(1 for r in rows if r["supported"])) for d, rows in sorted(doses.items())])
        if key in drugs:
            drugs[key]["endpoints"].append(endpoint)
            drugs[key]["names"] = sorted(set(drugs[key]["names"]) | {drug})
        else:
            drugs[key] = OrderedDict(id=key, label=drug, names=[drug], synthetic=False, session=None,
                                     structure_status=None, endpoints=[endpoint])
    listed = list(drugs.values())
    for d in listed:
        d["comparable"] = any(dose["cells"] >= 2 for e in d["endpoints"] for dose in e["doses"])
    examples = [ex for ex in (_load_json(p) for p in sorted(COMPARE_DIR.glob("*.json"))) if ex]
    example_ids = [d["id"] for d in listed for ex in examples
                   if any(e["endpoint"] == "cycling" and e.get("name") == ex.get("drug") for e in d["endpoints"])]
    default = next((d["id"] for d in listed if d["session"] and d["comparable"]), None) or \
        next(iter(example_ids), None) or \
        next((d["id"] for d in listed if d["comparable"] and any(
            dose.get("supported", 0) >= 2 for e in d["endpoints"] for dose in e["doses"])), None) or \
        next((d["id"] for d in listed if d["comparable"]), None)
    return OrderedDict(
        drugs=listed, default=default, endpoints=ENDPOINTS,
        session=OrderedDict(kind=kind, source=source, synthetic_inputs=kind == "synthetic",
                            synthetic_model=bool(state.get("models", {}).get("synthetic")),
                            published_imported=bool(state.get("published") and state["published"].get("imported"))),
        cell_state=OrderedDict(source=cs["source"], examples=cs.get("examples", []),
                               import_commands=cs.get("import_commands", [])),
        notices=[n for n in (SYNTHETIC_INPUTS if kind == "synthetic" else None,
                             SYNTHETIC_MODEL if state.get("models", {}).get("synthetic") else None) if n])


# ---------------------------------------------------------------------------
# One comparison
# ---------------------------------------------------------------------------
def _pick(values, wanted, fallback):
    return wanted if wanted in values else fallback


def view(state, cell_state, literature, drug, endpoint=None, dose=None, a=None, b=None, chembl=None):
    listing = options(state, cell_state, literature)
    drugs = {d["id"]: d for d in listing["drugs"]}
    key = listing["default"] if not drug else next(
        (k for k in (str(drug), str(drug).casefold(), norm(drug)) if k in drugs),
        next((d["id"] for d in listing["drugs"] if str(drug).casefold() in {n.casefold() for n in d["names"]}), None))
    if key not in drugs:
        raise CompareRefused("No measurement or plate layout for this drug on this machine. Choose one from the list.")
    entry = drugs[key]
    endpoints = [e["endpoint"] for e in entry["endpoints"]]
    chosen = _pick(endpoints, endpoint, endpoints[0])
    if endpoint and endpoint not in endpoints:
        raise CompareRefused(f"{entry['label']} has no {ENDPOINTS.get(endpoint, {}).get('name', endpoint)} data on "
                             f"this machine; it has {', '.join(ENDPOINTS[e]['name'] for e in endpoints)}.")
    block = next(e for e in entry["endpoints"] if e["endpoint"] == chosen)
    doses = [d["id"] for d in block["doses"]]
    if dose is not None and str(dose) not in doses:
        ids = {str(_float(d)): d for d in doses}
        if chosen == "cycling" and str(_float(dose)) in ids:
            dose = ids[str(_float(dose))]
        else:
            raise CompareRefused("This dose has no measurement or layout for this drug and endpoint. Choose one of: "
                                 + ", ".join(d["label"] for d in block["doses"]))
    if dose is None and chosen == "cycling":
        dose = next((str(ex["dose_uM"]) for ex in (_load_json(p) for p in sorted(COMPARE_DIR.glob("*.json")))
                     if ex and ex.get("drug") == block.get("name") and str(ex.get("dose_uM")) in doses), None)
    if dose is None:
        dose = next((d["id"] for d in block["doses"] if d.get("supported", 0) >= 2), None) or \
            next((d["id"] for d in block["doses"] if d["cells"] >= 2), doses[0])
    dose = str(dose)
    out = (_viability(state, literature, entry, block, dose, a, b, chembl) if chosen == "viability"
           else _cycling(cell_state, literature, entry, block, dose, a, b, chembl))
    out["choices"]["endpoints"] = [OrderedDict(id=e, name=ENDPOINTS[e]["name"]) for e in endpoints]
    out["choices"]["doses"] = block["doses"]
    out["drug"] = OrderedDict((k, entry[k]) for k in ("id", "label", "names", "synthetic", "session",
                                                      "structure_status"))
    out["notices"] = listing["notices"] if chosen == "viability" else []
    out["separation"] = ("Viability and RNA-defined cycling fraction are different endpoints with different units. "
                         "They are never placed on one axis, and each is predicted only by its own models.")
    return out


def _resolve_cell(cells, wanted, role):
    """A requested cell model by id or name (any case). A name that matches none is refused, never replaced."""
    if wanted in (None, ""):
        return None
    for c in cells:
        if wanted == c["id"] or str(wanted).casefold() in {str(c["id"]).casefold(),
                                                           str(c.get("name") or "").casefold()}:
            return c["id"]
    listed = [c["id"] for c in cells]
    raise CompareRefused(f"Cell model {role} '{wanted}' has no measurement or plate layout at this drug and dose. "
                         f"Choose one of: {', '.join(listed[:30])}{' …' if len(listed) > 30 else ''}")


def _default_pair(cells, a, b, preferred=()):
    ids = [c["id"] for c in cells]
    a, b = _resolve_cell(cells, a, "A"), _resolve_cell(cells, b, "B")
    if a is not None and a == b:
        raise CompareRefused("Cell models A and B are the same; choose two different cell models.")
    if a in ids and b in ids:
        return a, b
    first = [p for p in preferred if p in ids]
    ranked = first + [c["id"] for c in sorted(cells, key=lambda c: (not c.get("measured", True),
                                                                    not c.get("predicted", True)))
                      if c["id"] not in first]
    a = a if a in ids else ranked[0] if ranked else None
    b = b if b in ids and b != a else next((i for i in ranked if i != a), None)
    return a, b


def _difference(x, y):
    return None if x is None or y is None else x - y


# -- viability -----------------------------------------------------------------------
def _viability(state, literature, entry, block, dose, a, b, chembl):
    group = next(g for g in state["groups"] if g["group_id"] == dose)
    cells = _session_cells(state, group)
    published = state.get("published")
    preferred = [c["name"] for c in published["q1"]["cells"]] if published else []
    a, b = _default_pair(cells, a, b, preferred)
    conditions = {c["sample"]: c for c in state["conditions"] if c["condition_id"] in group["members"]}
    samples = {s["sample_code"]: s for s in state.get("samples", [])}
    record = _record_for(state, group["compound"]) or {}
    kind = _session_kind(state)
    mode = state.get("mode", {})

    def measured(c):
        m = c.get("measured")
        if published and not published.get("imported"):
            return OrderedDict(status="import_needed", value=None, text=(
                "Not on this machine. Helios stores no GDSC2 reading: import the official archive and the wells are "
                "extracted and checked here."))
        if m is None:
            text = ("Not loaded. Blinded mode refuses outcomes until the predictions are sealed."
                    if mode.get("blinded") and not mode.get("outcomes_loaded") else "No outcomes file loaded.")
            return OrderedDict(status="not_loaded", value=None, text=text)
        v = m.get("viability")
        if not v:
            return OrderedDict(status="not_measured", value=None, text=m.get("viability_note"))
        return OrderedDict(status="measured", value=v["value"], percent_of_vehicle=v.get("percent_of_vehicle"),
                           n_wells=v.get("n_wells"), n_plates=v.get("n_plates"), plates=v.get("plates"),
                           method=v.get("method"), summary=v.get("summary"), unit=v.get("unit"),
                           source=m.get("source"), synthetic=kind == "synthetic",
                           other_readouts=m.get("other_readouts", []))

    def predictions(c):
        out = []
        for model in VIABILITY_MODELS:
            p = c["predicted"].get(model, {})
            out.append(OrderedDict(model=model, label=state["model_labels"][model], status=p.get("status"),
                                   value=p.get("value") if p.get("status") == "predicted" else None,
                                   reason=p.get("reason"), reason_code=p.get("reason_code"),
                                   checkpoint=p.get("checkpoint"), flags=p.get("flags", []),
                                   synthetic_model=bool(state["models"].get("synthetic"))))
        return out

    def evidence(c):
        meta = samples.get(c["sample"], {})
        return OrderedDict(
            sample_type=c.get("sample_type") or c.get("sample_type_as_uploaded"),
            tissue=c.get("tissue"), donor_code=c.get("donor_code"),
            in_supported_domain=meta.get("model_evidence") == "supported",
            note=meta.get("model_evidence_note"),
            tissue_seen_in_training=meta.get("tissue_seen_in_training"),
            pretreatment_rna=(("DepMap 24Q4, from this machine's local copy" if state.get("published") else "uploaded")
                              if meta.get("has_expression") else
                              "DepMap 24Q4 not on this machine" if state.get("published") else
                              "DNA variant file only" if (state.get("expression") or {}).get("kind") == "dna" else
                              "none for this sample"),
            wells=[f"{p} {w}" for p, w in c.get("wells", [])])

    side = []
    for role, sample in (("A", a), ("B", b)):
        if sample is None:
            continue
        c = conditions[sample]
        side.append(OrderedDict(role=role, id=sample, label=sample, measured=measured(c),
                                predictions=predictions(c), evidence=evidence(c)))
    ready = len(side) == 2 and a != b
    diff = OrderedDict(measured=None, percent_points=None, predictions=OrderedDict())
    if ready:
        ma, mb = side[0]["measured"], side[1]["measured"]
        diff["measured"] = _difference(ma.get("value"), mb.get("value"))
        diff["percent_points"] = _difference(ma.get("percent_of_vehicle"), mb.get("percent_of_vehicle"))
        for i, model in enumerate(VIABILITY_MODELS):
            diff["predictions"][model] = _difference(side[0]["predictions"][i]["value"],
                                                     side[1]["predictions"][i]["value"])
    exposure = _exposure_label(state, group)
    endpoint = OrderedDict(ENDPOINTS["viability"])
    endpoint.update(predicted_unit=state.get("predicted_unit"),
                    assay=_assay(state, kind), exposure=_exposure(state, exposure))
    cautions = []
    if ready and side[0]["evidence"]["sample_type"] != side[1]["evidence"]["sample_type"]:
        cautions.append("The two samples are of different types: a measured difference mixes sample type with "
                        "response.")
    if published and published.get("imported"):
        cautions.append(published["q2"].get("signal_note") or "")
    if published and ready and any(p.get("reason_code") == "missing_expression"
                                   for s in side for p in s["predictions"]):
        cautions.append("E2 and scaled E2 are withheld for this pair because the public DepMap 24Q4 expression "
                        "(.data-cache/depmap-24q4, OmicsExpressionProteinCodingGenesTPMLogp1) is not on this "
                        "machine. E0 and E1 need no expression. See docs/research-beta.md, 'Research weights'.")
    return OrderedDict(
        endpoint=endpoint, synthetic=OrderedDict(inputs=kind == "synthetic",
                                                 model=bool(state["models"].get("synthetic"))),
        selection=OrderedDict(endpoint="viability", dose=dose, dose_label=dose_label(
            group["concentration"], group["unit"], exposure), a=a, b=b),
        choices=OrderedDict(cells=cells), ready=ready,
        message=None if ready else "Choose two different samples measured at this drug and dose.",
        cells=side, difference=diff, cautions=[c for c in cautions if c],
        drug_evidence=_drug_evidence(record, literature, chembl),
        source=_viability_source(state, kind, side),
        literature=_viability_literature(state, record, literature, side),
        reproduce=_viability_commands(kind, entry, dose, a, b))


def _assay(state, kind):
    if kind == "published":
        return state["published"]["q1"]["assay"]["name"]
    if kind == "synthetic":
        return "SYNTHETIC luminescence (RLU) generated by Helios's example writer; no assay was run"
    up = (state.get("uploads") or {}).get("outcomes")
    return f"as uploaded in {up['name']}" if up else "no outcomes file loaded"


def _exposure(state, recorded):
    if state.get("published"):
        return OrderedDict(recorded=recorded, statement=state["published"]["q1"]["assay"]["exposure"]["statement"])
    return OrderedDict(recorded=recorded, statement=(f"{recorded} as written in the plate map." if recorded else
                                                     "No exposure written in the plate map."))


def _viability_source(state, kind, side):
    uploads = state.get("uploads") or {}
    files = [OrderedDict(role=role, name=f["name"], sha256=f.get("sha256"))
             for role, f in (("plate map", uploads.get("plate")), ("outcomes", uploads.get("outcomes")),
                             ("samples", uploads.get("samples")), ("expression", uploads.get("expression")))
             if f]
    if kind == "published":
        p = state["published"]
        q1 = p["q1"]
        study, at = q1["study"], q1["attribution"]
        rows = []
        if p.get("imported"):
            ids = {s["id"] for s in side}
            for plate in p["q2"]["plates"]:
                if plate["cell"] in ids:
                    rows.append(OrderedDict(cell=plate["cell"], plate=plate["barcode"],
                                            well=plate["drug_well"]["well"], position=plate["drug_well"]["position"],
                                            reading=plate["drug_well"]["intensity"],
                                            vehicle_wells=plate["controls"]["vehicle_wells"],
                                            vehicle_mean=plate["controls"]["vehicle_mean"],
                                            blank_wells=plate["controls"]["blank_wells"],
                                            blank_mean=plate["controls"]["blank_mean"],
                                            percent_of_vehicle=100.0 * plate["viability"], log2=plate["log2"]))
        return OrderedDict(
            kind="published", dataset=f"{study['name']}, release {study['release']}",
            role=study.get("role"), links=[
                OrderedDict(label="Release file (official archive)", href=study["url"]),
                OrderedDict(label="Data dictionary", href=study["dictionary_url"]),
                OrderedDict(label="Data usage policy", href=at["policy_url"])] + [
                OrderedDict(label=f"{c['name']} · Cell Model Passports", href=c["links"]["cell_model_passports"])
                for c in q1["cells"]] + [
                OrderedDict(label=f"{c['name']} · Cellosaurus", href=c["links"]["cellosaurus"]) for c in q1["cells"]],
            how_to_find=study.get("how_to_find_a_well"), attribution=at["text"], citation=study.get("citation"),
            archive=OrderedDict(file=study["file"], bytes=study["file_bytes"], sha256=study["file_sha256"],
                                imported=bool(p.get("imported")),
                                receipt=(p.get("import") or {}).get("archive_sha256")),
            rows=rows, files=files,
            note=None if p.get("imported") else "Import the archive to see the wells and their readings.")
    if kind == "synthetic":
        return OrderedDict(kind="synthetic", dataset="SYNTHETIC example generated by Helios (examples/workspace/)",
                           links=[], files=files, rows=[], attribution=None,
                           note=("Every value was generated from a fixed random seed; no cell, plate or assay "
                                 "stands behind it."))
    return OrderedDict(kind="upload", dataset="Files uploaded in this session (kept on this machine)", links=[],
                       files=files, rows=[], attribution=None,
                       note="The wells behind each value are listed under each sample; open the Plate tab to click them.")


def _drug_evidence(record, literature, chembl):
    s = record.get("structure") or {}
    status = record.get("status")
    status_text = {
        "matched": "A frozen viability model exists for this exact structure.",
        "weights_unavailable": "Research weights are not installed, so the structure is not matched to a model.",
        "structures_unavailable": ("Research weights are installed, but the public PRISM 19Q4 treatment table that "
                                   "matches their compounds to structures is not on this machine "
                                   "(python src/prism_loader.py load)."),
        "no_model": ("No Helios model for this structure: each drug has its own coefficients, so nothing here predicts "
                     "an unseen molecule."),
        "ambiguous": "The structure equals more than one catalog entry; no single model applies.",
        "several_compounds": "The file holds several compounds; nothing is matched until it holds one.",
        "not_provided": "Named in the plate map only: no structure was uploaded and the name is not a catalog id.",
        "unreadable": "The structure file could not be read as a molecule.",
    }.get(status, None)
    key = s.get("parent_inchikey")
    return OrderedDict(
        status=status, status_text=status_text, inchikey=key, formula=s.get("formula"),
        molecular_weight=s.get("molecular_weight"), svg=s.get("svg"),
        catalog=[OrderedDict(compound_id=c["compound_id"], names=c.get("names", [])) for c in record.get("catalog", [])],
        literature_records=_literature_by_key(literature, key[:14] if key else None),
        chembl=_chembl(chembl, key))


def _literature_by_key(literature, key):
    if literature is None or not key:
        return None
    literature._load()
    entry = literature.index.get(key)
    if not entry:
        return OrderedDict(found=False, source=literature.source, text=(
            "No record for this structure in the frozen literature corpus on this machine"
            + (" (a fresh clone holds only the committed examples)." if literature.source != "local" else ".")))
    records = entry.get("records", [])
    pot = entry.get("potency") or {}
    return OrderedDict(found=True, source=literature.source, names=entry.get("names"), chembl_id=entry.get("chembl"),
                       records=len(records), published_measurements=sum(
                           1 for r in records if r.get("evidence_type") == "A" and r.get("effect_pp") is not None),
                       potency_n=pot.get("n"), potency_median_uM=pot.get("median_uM"),
                       text=("These records describe the cell cycle (cells in S or G2/M), a different endpoint from "
                             "viability; the IC50/GI50 values summarised as potency are viability-type "
                             "measurements in human cell lines."))


def _chembl(chembl, query):
    if not query:
        return None
    if chembl is None:
        return OrderedDict(available=False, text="The ChEMBL 37 index is not built on this machine.",
                           commands=CHEMBL_COMMANDS)
    try:
        r = chembl(query)
    except FileNotFoundError:
        return OrderedDict(available=False, text="The ChEMBL 37 index is not built on this machine.",
                           commands=CHEMBL_COMMANDS)
    s = r["summary"]
    per = r["published_target_or_assay_evidence"]["per_parent"]
    cells = r["human_cell_measurements"]["published_in_chembl"]["per_parent"]
    return OrderedDict(
        available=True, release=r["release"], license=r["license"], query_kind=r["query_kind"],
        matches=[m["chembl_id"] for m in r["chembl_matches"][:5]], match_count=r["chembl_match_count"],
        published_target_or_mechanism_evidence=s["published_target_or_mechanism_evidence"],
        human_cell_measurements_in_chembl=s["human_cell_measurements_published_in_chembl"],
        human_cell_measurements_in_qhl_releases=s["human_cell_measurements_in_qhl_releases"],
        documents=sum(int(p.get("n_documents") or 0) for p in per),
        target_potency=sum(int(p.get("n_published_target_potency") or 0) for p in per),
        mechanisms=sorted({m.strip() for p in per for m in str(p.get("mechanisms") or "").split(";") if m.strip()})[:6],
        human_cell_line_activities=sum(int(c.get("n_human_cell_line_activities") or 0) for c in cells),
        human_cell_lines=max([int(c.get("n_human_cell_lines") or 0) for c in cells] or [0]),
        links=[OrderedDict(label=f"ChEMBL {m}", href=f"https://www.ebi.ac.uk/chembl/compound_report_card/{m}/")
               for m in [x["chembl_id"] for x in r["chembl_matches"][:3]]],
        text="Counts from the local ChEMBL 37 index; evidence about the compound, not a Helios measurement.")


def _viability_literature(state, record, literature, side):
    published = state.get("published")
    if published and published.get("imported"):
        q4 = published["q4"]
        pair = q4["published_for_pair"]
        ids = [s["id"] for s in side]
        rows = [OrderedDict(cell=name, **values) for name, values in pair["rows"].items() if name in ids]
        return OrderedDict(
            kind="published_association", verdict=q4["explanation"][0], explanation=q4["explanation"][1:],
            association=q4["association"], sources=q4["sources"], where=pair["where"], assay=pair["assay"],
            columns=pair["columns"], rows=rows,
            text=("The source study's own measurements, from a different lab, assay length and plate format; shown "
                  "beside the GDSC2 values, never merged with them."))
    if published:
        return OrderedDict(kind="pending", text="Import the archive first: the literature comparison is made against "
                                                "the measured pair.")
    key = ((record.get("structure") or {}).get("parent_inchikey") or "")[:14] or None
    found = _literature_by_key(literature, key)
    return OrderedDict(kind="records_by_structure" if found and found.get("found") else "none", summary=found,
                       text=("No published viability measurement for this compound in these cell models is stored "
                             "on this machine." if not (found and found.get("found")) else
                             "Published records for this structure are about the cell cycle; open the Cell state tab "
                             "for them. No published viability measurement for these samples is stored here."))


def _viability_commands(kind, entry, dose, a, b):
    if kind == "upload":
        return ["python src/workspace.py predict --drug <file> --samples <file> --expression <file> --plate <file> "
                "--outcomes <file> --out <folder>"]
    load = "published" if kind == "published" else "synthetic"
    return [f"python src/workspace.py compare --load {load} --drug '{entry['label']}' --endpoint viability "
            f"--dose '{dose}' --a '{a}' --b '{b}'"]


# -- cycling ---------------------------------------------------------------------------
def _cycling(cell_state, literature, entry, block, dose, a, b, chembl):
    drug = block["name"]
    cs = cell_state.options()
    rows = [c for c in cs["conditions"] if c["drug"] == drug and str(c["dose_uM"]) == dose]
    cells = [OrderedDict(id=c["cell_line"], label=(f"{c['cell_name']} ({c['cell_line']})" if c.get("cell_name")
                                                   else c["cell_line"]) + ("" if c["supported"] else
                                                                           " · no held-out prediction"),
                         sample_type="cell line", measured=True, predicted=c["supported"],
                         name=c.get("cell_name"), treated_wells=c["treated_wells"], plates=c["plates"],
                         treated_cells=c["treated_cells"]) for c in rows]
    preferred = []
    for path in sorted(COMPARE_DIR.glob("*.json")):
        ex = _load_json(path) or {}
        if ex.get("drug") == drug and str(ex.get("dose_uM")) == dose:
            preferred = [ex["selection"]["a"], ex["selection"]["b"]]
    a, b = _default_pair(sorted(cells, key=lambda c: (not c["predicted"], -c["treated_cells"])), a, b, preferred)
    side, views = [], {}
    for role, line in (("A", a), ("B", b)):
        if line is None:
            continue
        v = cell_state.view(drug, dose, line)
        views[role] = v
        side.append(_cycling_side(role, v))
    ready = len(side) == 2 and a != b
    diff = OrderedDict(measured=None, predictions=OrderedDict())
    if ready:
        diff["measured"] = _difference(side[0]["measured"]["value"], side[1]["measured"]["value"])
        for i, model in enumerate(CELL_MODELS):
            diff["predictions"][model] = _difference(side[0]["predictions"][i]["value"],
                                                     side[1]["predictions"][i]["value"])
    cautions = _cycling_cautions(side, ready)
    lit = _cycling_literature(literature, drug, dose, side, ready)
    endpoint = OrderedDict(ENDPOINTS["cycling"])
    endpoint.update(predicted_unit="pp, the same quantity as the measurement",
                    assay="Tahoe-100M: single-cell RNA profiles of pooled cancer cell lines (release 349e2a5)",
                    exposure=OrderedDict(recorded="24 h", statement="Profiled 24 h after treatment, with same-plate "
                                                                    "DMSO wells profiled at the same time."))
    return OrderedDict(
        endpoint=endpoint, synthetic=OrderedDict(inputs=False, model=False),
        selection=OrderedDict(endpoint="cycling", dose=dose, dose_label=dose_label(dose, "uM", "24 h"), a=a, b=b),
        choices=OrderedDict(cells=cells), ready=ready,
        message=None if ready else ("Only one cell model was measured at this dose on this machine. Import the "
                                    "release to compare two." if len(cells) < 2 else "Choose two different lines."),
        cells=side, difference=diff, cautions=cautions,
        drug_evidence=OrderedDict(status=None, chembl=_chembl(chembl, (lit.get("chembl_id") or None))),
        source=_cycling_source(cell_state, views, cs),
        literature=lit,
        reproduce=[f"python src/workspace.py compare --endpoint cycling --drug '{drug}' --dose {dose} "
                   f"--a {a} --b {b}"] + [f"python src/cell_state_view.py --drug '{drug}' --dose {dose} --line {x}"
                                          for x in (a, b) if x] +
                  [f"python src/literature_view.py --drug '{drug}' --dose {dose} --line {x}" for x in (a, b) if x])


def _cycling_side(role, v):
    s = v["summary"]
    plates = [OrderedDict(plate=e["plate"], treated_well=e["treated_well"], vehicle_wells=e["vehicle_wells"],
                          treated_cells=(e["treated"] or {}).get("n"), vehicle_cells=(e["vehicle"] or {}).get("n"),
                          cycling_vehicle=e["cycling_vehicle"], cycling_treated=e["cycling_treated"],
                          measured=e["measured_delta_pp"], covered=e["covered"],
                          predicted=OrderedDict((m, e["predicted_delta_pp"].get(m)) for m in CELL_MODELS),
                          status=OrderedDict((m, e["prediction_status"].get(m)) for m in CELL_MODELS),
                          replicate=e.get("replicate_delta_pp"), training=e["training"])
              for e in v["experiments"]]
    preds = []
    for m in CELL_MODELS:
        value = s["predicted_delta_pp_mean"].get(m)
        statuses = sorted({p["status"][m] for p in plates if p["status"].get(m)})
        if m == "M0_no_change":
            value, status = (0.0 if value is None else value), "reference"
        else:
            status = "predicted" if value is not None else "withheld"
        preds.append(OrderedDict(model=m, label=v["model_labels"][m], status=status, value=value,
                                 reason=None if status == "predicted" else "; ".join(statuses),
                                 held_out=status == "predicted" and m != "M0_no_change", synthetic_model=False,
                                 checkpoint="held-out fold predictions (experiments/tahoe-cell-state-1)"))
    values = [p["measured"] for p in plates if p["measured"] is not None]
    return OrderedDict(
        role=role, id=v["cell_line"], label=f"{v['cell_name']} ({v['cell_line']})" if v.get("cell_name")
        else v["cell_line"],
        measured=OrderedDict(status="measured" if s["measured_delta_pp_mean"] is not None else "not_measured",
                             value=s["measured_delta_pp_mean"], n_plates=len(values),
                             spread=(max(values) - min(values)) if len(values) > 1 else None,
                             treated_cells=s["treated_cells"], vehicle_cells=s["vehicle_cells"],
                             treated_wells=s["treated_wells"], unit=ENDPOINTS["cycling"]["measured_unit"],
                             summary="mean over the eligible treated wells (one per plate)", plates=plates,
                             synthetic=False),
        predictions=preds,
        evidence=OrderedDict(sample_type="cell line", in_supported_domain=v["supported"],
                             note=None if v["supported"] else (
                                 "No held-out prediction: fewer than five training conditions remained after this "
                                 "plate and this line were left out."),
                             training_status=v["training_status"], not_eligible=v["not_eligible"]))


def _cycling_cautions(side, ready):
    out = []
    rep = _load_json(REPEATABILITY) or {}
    vv = rep.get("vehicle_against_vehicle", {})
    for s in side:
        spread = s["measured"]["spread"]
        if spread is not None and vv.get("mean_absolute_difference_pp") and spread > 3 * vv[
                "mean_absolute_difference_pp"]:
            out.append(f"{s['label']}: its {s['measured']['n_plates']} plates differ by {spread:.1f} pp, more than "
                       f"three times the {vv['mean_absolute_difference_pp']:.1f} pp by which two DMSO wells of one "
                       "plate differ with no drug (experiments/tahoe-cell-state-1/plate-repeatability.json). The "
                       "mean hides that disagreement; read the per-plate rows.")
    if ready:
        wa = {(p["plate"], p["treated_well"]) for p in side[0]["measured"]["plates"]}
        wb = {(p["plate"], p["treated_well"]) for p in side[1]["measured"]["plates"]}
        shared = sorted(wa & wb)
        if shared:
            out.append(f"Both lines were profiled from the same treated well on {len(shared)} plate(s) "
                       f"({', '.join(f'{p} {w}' for p, w in shared)}): Tahoe-100M pools cell lines in each well, so "
                       "A − B on one plate compares cells given the same treatment in the same well.")
    return out


def _cycling_source(cell_state, views, cs):
    rows = []
    for role, v in views.items():
        for e in v["experiments"]:
            rows.append(OrderedDict(cell=v["cell_line"], name=v.get("cell_name"), plate=e["plate"],
                                    treated_well=e["treated_well"], vehicle_wells=e["vehicle_wells"],
                                    treated_cells=(e["treated"] or {}).get("n"),
                                    vehicle_cells=(e["vehicle"] or {}).get("n"), measured=e["measured_delta_pp"]))
    any_view = next(iter(views.values()), None)
    return OrderedDict(
        kind="tahoe", dataset="Tahoe-100M (Tahoe Therapeutics), release 349e2a5, pinned",
        links=[OrderedDict(label="Tahoe-100M release (pinned)", href=any_view["release_link"] if any_view else
                           "https://huggingface.co/datasets/tahoebio/Tahoe-100M")],
        stored=("this machine's import (.data-cache/tahoe-cell-state-1)" if cs["source"] == "local" else
                "committed examples: " + ", ".join(cs.get("examples", []))),
        rows=rows, attribution="Tahoe-100M, Tahoe Therapeutics; see the release page for its license and citation.",
        note=("Sample ids are the release's treated-well ids; the DMSO wells are the same plate's vehicle wells for "
              "the same line."), import_commands=cs.get("import_commands", []))


def _signed(value):
    return "none" if value is None else f"{value:+d}" if value else "0"


def _mechanism_note(key):
    data = _load_json(MECHANISM_VERIFICATION) or {}
    for c in data.get("compounds", []):
        if c.get("compound_key") != key:
            continue
        rows = c.get("rows", [])
        statuses = sorted({r.get("status") for r in rows})
        if not rows:
            return None
        parts = []
        for r in rows:
            old = r.get("chembl35") or {}
            parts.append(f"ChEMBL 37: '{r.get('mechanism_of_action')}' (direction {_signed(r.get('direction'))}); "
                         + (f"ChEMBL 35, before the cut-off: '{old.get('mechanism_of_action')}' (direction "
                            f"{_signed(old.get('direction'))})" if old else "absent from ChEMBL 35")
                         + f": {r.get('status')}")
        return OrderedDict(statuses=statuses, direction_used=c.get("direction_chembl37"),
                           direction_verified=c.get("direction_verified"), rows=parts,
                           text=("The literature model's mechanism term used ChEMBL 37. The mechanism check "
                                 "(development evidence, experiments/mechanism-check-1) found this mapping "
                                 + ", ".join(statuses) + " against ChEMBL 35. The registered literature result "
                                 "is unchanged."))
    return None


def _cycling_literature(literature, drug, dose, side, ready):
    if literature is None:
        return OrderedDict(kind="none", text="No literature data loaded.")
    views = OrderedDict()
    for s in side:
        try:
            views[s["role"]] = literature.view(drug, dose, s["id"])
        except Exception as error:  # LiteratureRefused or a missing file: shown, not hidden
            views[s["role"]] = OrderedDict(available=False, note=str(error))
    first = next(iter(views.values()), None)
    if not first or not first.get("available"):
        return OrderedDict(kind="none", text=(first or {}).get("note") or "No literature records on this machine.",
                           reproduce=(first or {}).get("reproduce", []), status=(first or {}).get("status"),
                           benchmark=(first or {}).get("benchmark"))
    records = []
    for r in first["records"]:
        rid = r["record_id"]
        per = OrderedDict()
        for role, v in views.items():
            match = next((x for x in v.get("records", []) if x["record_id"] == rid), None)
            per[role] = OrderedDict(agreement=match["agreement_with_tahoe"] if match else None,
                                    same_line=bool(match and match.get("same_cell_line")),
                                    matches_condition=match["matches_condition"] if match else None,
                                    influence=match["influence"]["status"] if match else None)
        records.append(OrderedDict(
            record_id=rid, published_measurement=bool(r.get("published_measurement")), label=r.get("label"),
            source_links=r.get("source_links", []), cell_model=r.get("cell_model"),
            cellosaurus_id=r.get("cellosaurus_id"), tissue=r.get("tissue"), dose_uM=r.get("dose_uM"),
            dose_text=r.get("dose_text"), exposure_h=r.get("exposure_h"), exposure_text=r.get("exposure_text"),
            assay=r.get("assay"), endpoint_words=r.get("endpoint_words"), control=r.get("control"),
            effect_pp=r.get("effect_pp"), phase_deltas_pp=r.get("phase_deltas_pp"),
            control_value=r.get("control_value"), treated_value=r.get("treated_value"), units=r.get("units"),
            direction_words=r.get("direction_words"), sign=r.get("sign"),
            replicates=r.get("replicates") or r.get("uncertainty"), locator=r.get("locator"), quote=r.get("quote"),
            per_line=per))
    records.sort(key=lambda r: (not r["published_measurement"], r["record_id"]))
    predictions = OrderedDict((role, [OrderedDict(
        plate=p["plate"], measured=p["measured_delta_pp"], covered=p.get("covered"),
        with_literature=p["predicted_pp"].get("L1"), without_literature=p["predicted_pp"].get("L0"),
        swap=p["predicted_pp"].get("L1_swap"), error_with=p["absolute_error_pp"].get("L1"),
        error_without=p["absolute_error_pp"].get("L0"), arithmetic=p.get("arithmetic"))
        for p in v.get("predictions", [])]) for role, v in views.items())
    counts = first["counts"]
    return OrderedDict(
        kind="records", source=first["source"], status=first["status"], names=first.get("names"),
        chembl_id=first.get("chembl_id"), chembl_link=first.get("chembl_link"),
        benchmark=first.get("benchmark"), corpus=first.get("corpus"), separation=first.get("separation"),
        counts=OrderedDict(records=counts["records"], published_measurements=counts["published_measurements"],
                           more_cycling=counts["more_cycling"], less_cycling=counts["less_cycling"],
                           no_change=counts["no_change"],
                           same_line=OrderedDict((role, v["counts"]["same_cell_line"]) for role, v in views.items()),
                           agree=OrderedDict((role, v["counts"]["agree"]) for role, v in views.items()),
                           conflict=OrderedDict((role, v["counts"]["conflict"]) for role, v in views.items())),
        potency=first.get("potency"), records=records, predictions=predictions,
        mechanism=_mechanism_note(first.get("compound_key") or _compound_key(literature, drug)),
        reproduce=first.get("reproduce", []))


def _compound_key(literature, drug):
    literature._load()
    try:
        return literature._key_for(drug)
    except Exception:
        return None
