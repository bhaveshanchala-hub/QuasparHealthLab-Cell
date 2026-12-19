"""Read-only "What the literature measured" view for the workspace's Cell state tab.

For a chosen compound, dose and cell line it shows:

- every accepted published record of the compound from the frozen corpus (cut-off 2025-02-19): its experimental
  conditions, endpoint, effect, uncertainty, the exact table, figure or passage, and links to the original source;
- whether each record matches this condition (same cell line, dose within 10-fold) and whether it agrees or
  conflicts with the Tahoe measurement and with the other published records;
- which records actually influenced the literature model's held-out prediction, through which evidence type and
  with which fold weight, the arithmetic of the prediction, and the prespecified fallback wherever evidence is
  missing;
- the benchmark verdict, so the evidence stays readable whether or not the model improved.

A published measurement that Helios retrieved is labelled "Previously published measurement": it is not a Tahoe
measurement and not a Helios prediction.

Data come from this machine only: after ``python src/literature_benchmark.py run`` the view reads
``.data-cache/literature-evidence-1``; in a fresh clone it shows the committed worked example
(``experiments/literature-evidence-1/example.json``). Nothing here fits a model or makes a network request.
"""

from __future__ import annotations

import gzip
import json
import math
import re
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = ROOT / "experiments" / "literature-evidence-1"
LOCAL_DIR = ROOT / ".data-cache" / "literature-evidence-1"
INDEX_PATH = LOCAL_DIR / "evidence-index.json.gz"
PREDICTIONS_PATH = LOCAL_DIR / "predictions.json.gz"
EXAMPLE_PATH = EXP_DIR / "example.json"
COMPARE_DIR = ROOT / "examples" / "compare"     # committed two-line examples (src/compare_example.py)
RESULT_PATH = EXP_DIR / "result.json"
CORPUS_PATH = EXP_DIR / "corpus.json"
AUDIT_PATH = EXP_DIR / "audit.json"

DOSE_WINDOW = 10.0             # plan.json evidence_types.A: within 10-fold of the Tahoe dose
TAHOE_DIRECTION_PP = 2.0       # plan.json extraction.direction: changes under 2 pp count as no change
CUTOFF = "2025-02-19"
COMMANDS = [
    "python src/literature_corpus.py identifiers",
    "python src/literature_corpus.py search",
    "python src/literature_corpus.py freeze",
    "python src/literature_corpus.py fulltext",
    "python src/literature_extract.py extract",
    "python src/literature_benchmark.py run",
]
LABELS = OrderedDict(
    A="Previously published measurement",
    B="Published direction (different cell or assay context)",
    C="Curated mechanism (qualitative)",
)
EVIDENCE_TERMS = OrderedDict(
    A=("comparable_measurements", "wA", "EA",
       "E_A: published change in the fraction of cells in S or G2/M, same kind of measurement, within 10-fold of "
       "the dose"),
    B=("other_context", "wB", "EB", "E_B: direction of change in a different cell, dose window or assay, scaled "
                                    "by dose activity"),
    C=("mechanism", "wC", "EC", "E_C: mechanism direction from the prespecified map, scaled by dose activity"),
)
DIRECTION_WORDS = {1: "more cells in S or G2/M", -1: "fewer cells in S or G2/M", 0: "no change reported"}
ENDPOINTS = OrderedDict(
    cycling_fraction_dna="fraction of cells in S or G2/M by DNA content (flow cytometry)",
    cycling_fraction_rna="RNA-defined cycling fraction",
    s_phase_labelling="S-phase labelling (EdU/BrdU)",
    qualitative_cell_cycle="qualitative cell-cycle statement",
    mechanism="curated mechanism of action",
    potency="IC50/GI50 (viability, not cell-cycle state)",
)
STATUS = ("Development result: literature features come from a corpus frozen at 2025-02-19 that excludes Tahoe-100M "
          "and reserved test studies; weights were fitted on training folds only. Not independently tested.")
SEPARATION = ("Viability, IC50, proliferation rate and the RNA-defined cycling fraction are different measurements. "
              "Only directly compatible measurements (type A) supply a numerical shift; IC50/GI50 values only set "
              "how active a dose is, a(dose).")


class LiteratureRefused(ValueError):
    pass


def source_links(r):
    out = []
    if r.get("source_pmid"):
        out.append(OrderedDict(kind="PubMed", label=f"PMID {r['source_pmid']}",
                               href=f"https://pubmed.ncbi.nlm.nih.gov/{r['source_pmid']}/"))
    if r.get("source_pmcid"):
        out.append(OrderedDict(kind="PMC", label=r["source_pmcid"],
                               href=f"https://pmc.ncbi.nlm.nih.gov/articles/{r['source_pmcid']}/"))
    if r.get("source_doi"):
        out.append(OrderedDict(kind="DOI", label=r["source_doi"], href=f"https://doi.org/{r['source_doi']}"))
    m = re.search(r"document (CHEMBL\d+)", r.get("locator") or "")
    if m:
        out.append(OrderedDict(kind="ChEMBL", label=m.group(1),
                               href=f"https://www.ebi.ac.uk/chembl/document_report_card/{m.group(1)}/"))
    return out


def record_sign(r):
    """+1, -1 or 0 for the direction of change of the cycling fraction; None when the record has none."""
    if r.get("evidence_type") == "A" and r.get("effect_pp") is not None:
        e = r["effect_pp"]
        return 0 if abs(e) < TAHOE_DIRECTION_PP else (1 if e > 0 else -1)
    d = r.get("direction")
    return None if d is None else int(d)


def dose_ratio(r, dose):
    if not r.get("dose_uM") or not dose:
        return None
    return r["dose_uM"] / dose


def match_label(r, dose, line):
    parts = []
    if r.get("cellosaurus_id"):
        parts.append("same cell line" if r["cellosaurus_id"] == line else "different cell line")
    elif r.get("cell_model"):
        parts.append("cell model not in Cellosaurus crosswalk")
    else:
        parts.append("no cell model")
    ratio = dose_ratio(r, dose)
    if ratio is None:
        parts.append("no single dose")
    else:
        inside = abs(math.log10(ratio)) <= math.log10(DOSE_WINDOW)
        parts.append(f"dose {'within' if inside else 'outside'} 10-fold ({r['dose_uM']:g} µM vs {dose:g} µM)")
    if r.get("exposure_h") is not None:
        parts.append(f"{r['exposure_h']:g} h exposure vs 24 h")
    return "; ".join(parts)


def agreement(sign, tahoe_sign):
    if sign is None:
        return "no direction"
    if tahoe_sign is None:
        return "no Tahoe measurement"
    if tahoe_sign == 0:
        return "Tahoe measured little change (under 2 pp)" if sign else "agrees: no change"
    if sign == 0:
        return "conflicts: no change reported"
    return "agrees" if sign == tahoe_sign else "conflicts"


def _mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


class LiteratureData:
    """Literature records and literature-model predictions from local files, or the committed example."""

    def __init__(self, index_path=INDEX_PATH, predictions_path=PREDICTIONS_PATH, example_path=EXAMPLE_PATH,
                 result_path=RESULT_PATH, corpus_path=CORPUS_PATH, audit_path=AUDIT_PATH, *, compare_dir=None):
        self.paths = dict(index=Path(index_path), predictions=Path(predictions_path), example=Path(example_path),
                          result=Path(result_path), corpus=Path(corpus_path), audit=Path(audit_path))
        # The committed two-line examples sit beside the committed example; a custom example path gets none.
        self.compare_dir = Path(compare_dir) if compare_dir is not None else \
            (COMPARE_DIR if Path(example_path) == EXAMPLE_PATH else None)
        self._loaded = False

    def _read(self, key):
        p = self.paths[key]
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None

    def _load(self):
        if self._loaded:
            return
        self.index, self.preds = {}, defaultdict(list)
        self.result, self.corpus, self.audit = self._read("result"), self._read("corpus"), self._read("audit")
        if self.paths["index"].exists() and self.paths["predictions"].exists():
            with gzip.open(self.paths["index"], "rt", encoding="utf-8") as f:
                self.index = json.load(f)
            with gzip.open(self.paths["predictions"], "rt", encoding="utf-8") as f:
                for p in json.load(f):
                    self.preds[(p["drug"], float(p["dose_uM"]), p["cell_line"])].append(p)
            self.source = "local"
        elif self.paths["example"].exists():
            self._from_example(json.loads(self.paths["example"].read_text(encoding="utf-8")))
            self._add_compare_examples()
            self.source = "example"
        else:
            self.source = "none"
        self._loaded = True

    def _add_compare_examples(self):
        """The literature records and local-format predictions stored with a committed two-line example."""
        if self.compare_dir is None or not self.compare_dir.is_dir():
            return
        for path in sorted(self.compare_dir.glob("*.json")):
            lit = json.loads(path.read_text(encoding="utf-8")).get("literature")
            if not lit:
                continue
            self.index[lit["compound_key"]] = lit["entry"]
            for p in lit["predictions"]:
                key = (p["drug"], float(p["dose_uM"]), p["cell_line"])
                self.preds[key] = [q for q in self.preds[key] if q["sample"] != p["sample"]] + [p]

    def _from_example(self, ex):
        for key in ("worked", "helped_or_misled"):
            e = ex.get(key)
            if not e:
                continue
            k = e["compound_key"]
            recs = e.get("all_records_of_compound") or e.get("records_used") or e.get("type_A_records") or []
            entry = self.index.setdefault(k, OrderedDict(names=[e["drug"]], chembl=None, records=[], potency=None,
                                                         rejected={}))
            have = {r["record_id"] for r in entry["records"]}
            entry["records"].extend(r for r in recs if r["record_id"] not in have)
            if e.get("potency_records") is not None:
                entry["potency"] = OrderedDict(n=e["potency_records"], median_uM=e.get("potency_median_uM"),
                                               examples=[])
            w = e["fold_weights"]
            self.preds[(e["drug"], float(e["dose_uM"]), e["cell_line"])].append(OrderedDict(
                sample=e["sample"], plate=e["plate"], drug=e["drug"], dose_uM=e["dose_uM"], cell_line=e["cell_line"],
                compound_key=k, measured_delta_pp=e["measured_delta_pp"], covered=e.get("covered", True),
                **{m: e["predictions"].get(m) for m in ("M0", "M1", "L0", "L1", "L1_swap")},
                contributions=OrderedDict(b=w["b"], w0=w["w_m"], wA=w["w_EA"], wB=w["w_EB"], wC=w["w_EC"],
                                          m=e["features"]["m"], EA=e["features"]["E_A"] or 0.0,
                                          EB=e["features"]["E_B"] or 0.0, EC=e["features"]["E_C"] or 0.0),
                features=OrderedDict(EA=e["features"]["E_A"], EB=e["features"]["E_B"], EC=e["features"]["E_C"],
                                     a=e["features"]["a_dose"]),
                reasons=OrderedDict(EA_reason=e["reasons"]["E_A"], EB_reason=e["reasons"]["E_B"],
                                    EC_reason=e["reasons"]["E_C"], a_reason=e["reasons"]["a_dose"]),
                A_ids=e.get("A_ids", []), B_ids=e.get("B_ids", []), C_ids=e.get("C_ids", [])))

    # -- summaries ------------------------------------------------------------------
    def _benchmark(self):
        r = self.result
        if not r:
            return OrderedDict(available=False, status="The literature benchmark has not been run on this machine.",
                               reproduce=COMMANDS)
        pop = r["populations"]
        prim = pop["covered (primary)"]
        pick = lambda name, m: (pop.get(name) or {}).get(m)  # noqa: E731
        return OrderedDict(
            available=True, status=r["status"], verdict=r["decision"]["verdict"],
            l1_minus_l0=OrderedDict(value=r["decision"]["value"], interval_95=r["decision"]["interval_95"]),
            mae_pp=OrderedDict((m, (prim.get(m) or {}).get("value")) for m in ("M0", "M1", "L0", "L1", "L1_swap")),
            l1_minus_swap=(prim.get("L1 minus L1_swap") or {}).get("value"),
            conditions=prim["conditions"],
            directly_relevant=OrderedDict(
                conditions=(pop.get("covered, directly relevant evidence (E_A present)") or {}).get("conditions"),
                l1_minus_l0=pick("covered, directly relevant evidence (E_A present)", "L1 minus L0")),
            repeatability_room_pp=r["repeatability_ceiling"]["room_pp"],
            repeatability_reading=(f"On conditions measured on two plates, no change scores "
                                   f"{r['repeatability_ceiling']['no_change_mae_pp']:.2f} pp and a second plate "
                                   f"{r['repeatability_ceiling']['ceiling_mae_pp']:.2f} pp: about "
                                   f"{r['repeatability_ceiling']['room_pp']:.2f} pp is the most any predictor can "
                                   f"gain (post hoc, descriptive)."),
            source="experiments/literature-evidence-1/result.json")

    def _corpus(self):
        c, a = self.corpus, self.audit
        out = OrderedDict(cutoff=CUTOFF)
        if c:
            out.update(eligible=c.get("counts", {}).get("eligible"), excluded=c.get("counts", {}).get("excluded"),
                       source="experiments/literature-evidence-1/corpus.json")
        if a:
            out["audit"] = OrderedDict((k, a.get(k)) for k in ("accepted", "rejected", "summary") if k in a)
        return out

    # -- public ----------------------------------------------------------------------
    def view(self, drug, dose_uM, cell_line):
        self._load()
        try:
            dose = float(dose_uM)
        except (TypeError, ValueError):
            raise LiteratureRefused("The dose must be a number in µM") from None
        preds = sorted(self.preds.get((drug, dose, cell_line), []), key=lambda p: p["plate"])
        key = preds[0]["compound_key"] if preds else self._key_for(drug)
        entry = self.index.get(key) if key else None
        base = OrderedDict(drug=drug, dose_uM=dose, cell_line=cell_line, source=self.source, status=STATUS,
                           separation=SEPARATION, labels=LABELS, endpoints=ENDPOINTS,
                           benchmark=self._benchmark(), corpus=self._corpus(),
                           reproduce=COMMANDS if self.source != "local" else [])
        if self.source == "none":
            return base | OrderedDict(available=False, note="No literature evidence on this machine. Run the "
                                                            "commands below; they read only public sources.")
        if entry is None:
            return base | OrderedDict(
                available=False,
                note=("A fresh clone holds committed worked examples (Abemaciclib 0.05 µM in A549; Topotecan "
                      "(hydrochloride) 0.5 µM in BT-474 and SW480). Run the commands below to extract the "
                      "literature for every compound." if self.source == "example"
                      else "This compound has no entry in the literature index."))
        measured = _mean([p["measured_delta_pp"] for p in preds])
        tahoe_sign = None if measured is None else (0 if abs(measured) < TAHOE_DIRECTION_PP else
                                                     (1 if measured > 0 else -1))
        influence = self._influence(preds)
        records = []
        for r in entry["records"]:
            sign = record_sign(r)
            inf = influence.get(r["record_id"])
            records.append(OrderedDict(
                **r, label=LABELS.get(r.get("evidence_type") or "", "Published record without a direction"),
                published_measurement=r.get("evidence_type") == "A" and r.get("effect_pp") is not None,
                sign=sign, direction_words=DIRECTION_WORDS.get(sign) if sign is not None else None,
                matches_condition=match_label(r, dose, cell_line),
                same_cell_line=bool(r.get("cellosaurus_id")) and r.get("cellosaurus_id") == cell_line,
                dose_within_window=(dose_ratio(r, dose) is not None
                                    and abs(math.log10(dose_ratio(r, dose))) <= math.log10(DOSE_WINDOW)),
                agreement_with_tahoe=agreement(sign, tahoe_sign),
                influence=inf or OrderedDict(status="not used", detail=self._unused_reason(r, preds)),
                endpoint_words=ENDPOINTS.get(r.get("endpoint_class") or "", r.get("endpoint_class")),
                source_links=source_links(r)))
        order = {"influenced this prediction": 0, "considered, weight 0": 1, "not used": 2}
        records.sort(key=lambda x: (order.get(x["influence"]["status"], 3), x.get("evidence_type") or "Z",
                                    not x["same_cell_line"], x["record_id"]))
        signs = Counter(x["sign"] for x in records if x["sign"] is not None)
        conflict = signs.get(1, 0) > 0 and signs.get(-1, 0) > 0
        pot = entry.get("potency") or {}
        return base | OrderedDict(
            available=True, compound_key=key, names=entry.get("names"), chembl_id=entry.get("chembl"),
            chembl_link=(f"https://www.ebi.ac.uk/chembl/compound_report_card/{entry['chembl']}/"
                         if entry.get("chembl") else None),
            tahoe=OrderedDict(measured_delta_pp_mean=measured, direction=tahoe_sign,
                              rule=f"a Tahoe change under {TAHOE_DIRECTION_PP:g} pp counts as no change",
                              plates=len(preds)),
            predictions=[self._prediction(p) for p in preds],
            records=records,
            counts=OrderedDict(
                records=len(records), published_measurements=sum(1 for x in records if x["published_measurement"]),
                influenced=sum(1 for x in records if x["influence"]["status"] == "influenced this prediction"),
                same_cell_line=sum(1 for x in records if x["same_cell_line"]),
                agree=sum(1 for x in records if x["agreement_with_tahoe"].startswith("agrees")),
                conflict=sum(1 for x in records if x["agreement_with_tahoe"].startswith("conflicts")),
                more_cycling=signs.get(1, 0), less_cycling=signs.get(-1, 0), no_change=signs.get(0, 0)),
            literature_conflict=(f"The published records disagree: {signs.get(1, 0)} report more cells in S or "
                                 f"G2/M and {signs.get(-1, 0)} fewer." if conflict else None),
            potency=OrderedDict(n=pot.get("n", 0), median_uM=pot.get("median_uM"),
                                examples=pot.get("examples", []),
                                role="sets a(dose) = dose / (dose + median IC50/GI50), which scales E_B and E_C; "
                                     "never a cycling shift"),
            rejected=entry.get("rejected") or {})

    def _key_for(self, drug):
        for k, e in self.index.items():
            if drug in (e.get("names") or []):
                return k
        return None

    def _influence(self, preds):
        """record_id -> how it entered the held-out predictions of this condition (one per plate)."""
        out = {}
        n = len(preds)
        for t, (term, wkey, fkey, about) in EVIDENCE_TERMS.items():
            ids_key = f"{t}_ids"
            hits = defaultdict(list)
            for p in preds:
                c = p["contributions"] or {}
                ids = p.get(ids_key) or []
                for rid_ in ids:
                    hits[rid_].append((c.get(wkey) or 0.0, (c.get(wkey) or 0.0) * (c.get(fkey) or 0.0), len(ids),
                                       p["plate"]))
            for rid_, hs in hits.items():
                live = [h for h in hs if h[0] > 0]
                if live:
                    contrib = _mean([h[1] for h in live])
                    out[rid_] = OrderedDict(
                        status="influenced this prediction", evidence=t, feature=about,
                        weight=_mean([h[0] for h in live]), feature_contribution_pp=contrib,
                        records_sharing_feature=live[0][2], plates=f"{len(live)} of {n}",
                        detail=(f"one of {live[0][2]} record(s) behind {fkey.replace('E', 'E_')}; that term "
                                f"contributes {contrib:+.2f} pp (mean over {len(live)} held-out plate fold(s))"))
                elif rid_ not in out:
                    out[rid_] = OrderedDict(
                        status="considered, weight 0", evidence=t, feature=about, weight=0.0,
                        feature_contribution_pp=0.0, records_sharing_feature=hs[0][2], plates=f"0 of {n}",
                        detail=(f"entered {fkey.replace('E', 'E_')}, but the training folds gave that evidence type "
                                f"weight 0, so it did not move the prediction"))
        return out

    @staticmethod
    def _unused_reason(r, preds):
        if not preds:
            return "no held-out prediction for this condition"
        t = r.get("evidence_type")
        if t is None:
            return "no direction of change, so it cannot enter E_A, E_B or E_C"
        return "not selected for this condition"

    @staticmethod
    def _prediction(p):
        c = p["contributions"] or {}
        f = p.get("features") or {}
        terms = OrderedDict(
            intercept=c.get("b", 0.0), drug_and_dose=c.get("w0", 0.0) * c.get("m", 0.0),
            comparable_measurements=c.get("wA", 0.0) * c.get("EA", 0.0),
            other_context=c.get("wB", 0.0) * c.get("EB", 0.0), mechanism=c.get("wC", 0.0) * c.get("EC", 0.0))
        fallbacks = []
        reasons = p.get("reasons") or {}
        for t, (term, wkey, fkey, about) in EVIDENCE_TERMS.items():
            if f.get(fkey) is None:
                fallbacks.append(OrderedDict(evidence=t, value="0 (prespecified fallback: missing evidence adds "
                                                               "nothing)",
                                             why=reasons.get(f"{fkey}_reason")))
        if c.get("m", 0.0) == 0.0 and not p.get("covered"):
            fallbacks.append(OrderedDict(evidence="drug and dose", value="0 (no-change fallback)",
                                         why="fewer than 5 training conditions of this drug and dose"))
        return OrderedDict(
            plate=p["plate"], treated_well=p["sample"], covered=bool(p.get("covered")),
            measured_delta_pp=p["measured_delta_pp"],
            predicted_pp=OrderedDict((m, p.get(m)) for m in ("M0", "M1", "L0", "L1", "L1_swap")),
            absolute_error_pp=OrderedDict((m, abs(p[m] - p["measured_delta_pp"]) if p.get(m) is not None else None)
                                          for m in ("M0", "M1", "L0", "L1", "L1_swap")),
            weights=OrderedDict(b=c.get("b"), w_m=c.get("w0"), w_EA=c.get("wA"), w_EB=c.get("wB"),
                                w_EC=c.get("wC")),
            features=OrderedDict(m=c.get("m"), E_A=f.get("EA"), E_B=f.get("EB"), E_C=f.get("EC"), a_dose=f.get("a")),
            reasons=OrderedDict(E_A=reasons.get("EA_reason"), E_B=reasons.get("EB_reason"),
                                E_C=reasons.get("EC_reason"), a_dose=reasons.get("a_reason")),
            contributions=terms,
            arithmetic=" + ".join(f"{v:+.3f}" for v in terms.values()) + f" = {sum(terms.values()):+.3f} pp",
            fallbacks=fallbacks)


def main(argv=None):
    """Print the JSON the workspace receives for one condition, from this machine's files only."""
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--drug", required=True)
    ap.add_argument("--dose", required=True)
    ap.add_argument("--line", required=True)
    args = ap.parse_args(argv)
    try:
        out = LiteratureData().view(args.drug, args.dose, args.line)
    except LiteratureRefused as exc:
        print(json.dumps({"refused": str(exc)}, indent=1))
        return 2
    print(json.dumps(out, indent=1, default=float))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
