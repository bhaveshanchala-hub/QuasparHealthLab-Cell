#!/usr/bin/env python3
"""Accuracy scorecards for Helios Studio. Three separate reports; they are never combined into one number.

    python src/studio_scorecard.py direction-filter --out DIR    literature: passages shown under "the opposite"
    python src/studio_scorecard.py retrieval --out DIR           literature: what is and is not measured
    python src/studio_scorecard.py ranking --out DIR             ordering: what orders a case, and the evidence
    python src/studio_scorecard.py records --out DIR             record correctness of the local application

Each command writes one JSON file into DIR and refuses to write over an existing file, so a committed
record is never replaced. Nothing here uses or creates an answer key. The questions below are probes: they
have no "correct passage" attached, and every figure reported for them is a count of what the software
did, not a judgement of relevance. Relevance, stance and sufficiency need a frozen key reviewed by people
(experiments/evidence-library-2/key-policy.json), which does not exist yet for library 2.
"""
import argparse
import json
import sys
import time
from collections import OrderedDict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parent.parent

# Observations a researcher might type into "Which studies report the opposite?". Written by the developers
# as probes of the software's behaviour. They are not a benchmark and carry no expected answer.
PROBES = [
    "high tumor mutational burden predicts response to checkpoint blockade",
    "predicted HLA binding affinity identifies immunogenic neoantigens",
    "neoantigen specific T cells expand after personalized vaccination",
    "clonal neoantigens are associated with better outcome on immunotherapy",
    "peptide vaccines induce CD8 T cell responses in melanoma",
    "mRNA vaccine induced T cells persist for years in pancreatic cancer",
    "loss of HLA heterozygosity lets tumors escape T cell recognition",
    "mass spectrometry confirms presentation of mutated peptides on tumor cells",
    "frameshift mutations generate more immunogenic neoantigens than point mutations",
    "PD-L1 expression predicts benefit from anti-PD-1 therapy",
    "tumor infiltrating lymphocytes recognize autologous tumor neoantigens",
    "adoptive transfer of neoantigen reactive T cells causes tumor regression",
    "CD4 T cell responses dominate after long peptide vaccination",
    "interferon gamma ELISPOT detects vaccine induced responses in blood",
    "beta-2 microglobulin loss causes resistance to checkpoint inhibitors",
    "driver mutations such as KRAS G12D are recognized by T cells",
    "RNA expression of the mutated gene is required for T cell recognition",
    "dendritic cell vaccines improve survival in glioblastoma",
    "T cell receptor clonality increases after neoadjuvant immunotherapy",
    "microsatellite instability predicts response to pembrolizumab",
    "neoantigen vaccines combined with anti-PD-1 reduce recurrence in melanoma",
    "tumor heterogeneity limits the efficacy of neoantigen targeting",
    "self-similar peptides are less likely to be immunogenic",
    "exhausted T cells can be reinvigorated by PD-1 blockade",
    "immunopeptidomics detects only a small fraction of predicted neoantigens",
    "regulatory T cells suppress vaccine induced immunity",
    "circulating tumor DNA clearance tracks with response to immunotherapy",
    "epitope spreading occurs after cancer vaccination",
    "HLA class II neoantigens contribute to tumor control",
    "binding stability predicts immunogenicity better than binding affinity",
    "checkpoint blockade increases neoantigen specific T cell frequency",
    "antigen presentation machinery defects are common in resistant tumors",
    "personalized vaccines are feasible within clinically relevant timelines",
    "tertiary lymphoid structures are associated with response to immunotherapy",
    "gut microbiome composition influences response to anti-PD-1",
    "neoantigen load does not predict response in every tumor type",
    "T cells recognizing mutant p53 can be isolated from patients",
    "vaccine induced T cells infiltrate the tumor",
    "interferon signaling mutations cause acquired resistance",
    "low mutational burden tumors still respond to neoantigen vaccines",
    "peripheral blood T cells recognize predicted neoantigens before vaccination",
    "prior checkpoint therapy changes the neoantigen landscape",
    "CAR T cell persistence correlates with durable remission",
    "tumor cell killing by neoantigen specific T cells was shown in vitro",
    "proteasomal processing determines which peptides are displayed",
    "expression level of the source gene correlates with peptide presentation",
    "immune editing removes immunogenic neoantigens during tumor evolution",
    "oncolytic virus therapy increases T cell infiltration",
]
NEGATIVE = ("negative", "inconclusive")


def _write(out_dir, name, record):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / name
    if path.exists():
        raise SystemExit(f"{path} already exists. Choose a new directory: records are never written over.")
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    return path


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _own_coverage(sr, question):
    """Each claim's own share of the question's informative words, by the library's own measure."""
    index, _ = sr._index()
    bm = index.bm25(question)
    cov = bm / index.idf_mass(question)
    by_id = {c.get("id"): float(cov[i]) for i, c in enumerate(index.claims)}
    return by_id, (float(cov.max()) if len(cov) else 0.0)


def _shared_words(sr, question, statement):
    return sorted(set(sr._words(question)) & set(sr._words(statement or "")))


def direction_filter(methods=None):
    """For every probe, what "Which studies report the opposite?" displays, and whether each displayed passage
    would clear the library's coverage floor on its own or is shown only because some other passage did."""
    import inspect

    import studio_research as sr
    selectable = "method" in inspect.signature(sr.search).parameters
    methods = methods or (["legacy", "passage"] if selectable else ["as committed"])
    floor = sr.COVERAGE_FLOOR
    report = OrderedDict([
        ("format", "helios-direction-filter-check/1"), ("made_utc", _now()),
        ("library", sr.library_status().get("version")), ("probes", len(PROBES)), ("coverage_floor", floor),
        ("what_is_counted", "A displayed passage is counted as 'below the floor on its own' when its own lexical "
                            "coverage of the question is under the floor the library uses to say 'nothing here "
                            "matches'. This is the software's own criterion applied per passage, not a human "
                            "judgement of relevance."),
        ("methods", OrderedDict())])
    for method in methods:
        kw = {"method": method} if selectable else {}
        shown = weak = questions_cleared = questions_with_weak = questions_all_weak = top_not_negative = 0
        examples = []
        for q in PROBES:
            own, best = _own_coverage(sr, q)
            found = sr.search(q, direction=NEGATIVE, **kw)
            if found.get("below_floor"):
                continue
            questions_cleared += 1
            unfiltered = sr.search(q, **kw)
            top = (unfiltered.get("matches") or [{}])[0]
            top_dir = (top.get("assay_context") or {}).get("finding_direction")
            top_not_negative += top_dir not in NEGATIVE
            matches = found.get("matches") or []
            weak_here = [m for m in matches if own.get(m["id"], 0.0) < floor]
            shown += len(matches)
            weak += len(weak_here)
            questions_with_weak += bool(weak_here)
            questions_all_weak += bool(matches) and len(weak_here) == len(matches)
            for m in weak_here:
                examples.append(OrderedDict([
                    ("question", q), ("best_coverage_in_library", round(best, 3)),
                    ("top_passage_direction", top_dir), ("shown_claim", m["id"]),
                    ("shown_claim_direction", m["assay_context"]["finding_direction"]),
                    ("shown_claim_own_coverage", round(own.get(m["id"], 0.0), 3)),
                    ("words_shared_with_question", _shared_words(sr, q, m["statement"])),
                    ("citation", m["source"]["citation"])]))
        examples.sort(key=lambda e: e["shown_claim_own_coverage"])
        report["methods"][method] = OrderedDict([
            ("questions_where_the_library_matches", questions_cleared),
            ("of_those_top_passage_is_not_negative_or_inconclusive", top_not_negative),
            ("passages_shown_as_the_opposite", shown),
            ("shown_passages_below_the_floor_on_their_own", weak),
            ("questions_showing_at_least_one_such_passage", questions_with_weak),
            ("questions_where_every_shown_passage_is_such", questions_all_weak),
            ("lowest_own_coverage_examples", examples[:12])])
    return report


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("direction-filter", "retrieval", "ranking", "records"))
    p.add_argument("--out", required=True, help="a new directory outside any committed record")
    a = p.parse_args(argv)
    if a.command == "direction-filter":
        record = direction_filter()
        path = _write(a.out, "direction-filter.json", record)
        for method, r in record["methods"].items():
            print(method, json.dumps({k: v for k, v in r.items() if k != "lowest_own_coverage_examples"}))
    else:
        raise SystemExit("not built yet")
    print("wrote", path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
