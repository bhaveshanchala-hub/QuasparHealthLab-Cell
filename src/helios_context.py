#!/usr/bin/env python3
"""helios_context: the biological context of a piece of evidence, and whether it applies to a question.

A finding is only as general as the setting it was made in. A result from mouse tumours, from a cell line,
from blood rather than tumour, from RNA rather than protein, or from one cancer type does not automatically
hold in another setting. This module gives every library claim a structured `context` drawn from a fixed
vocabulary, reads the context a free-text question asks about, and compares the two dimension by dimension.

Nothing here predicts anything. `compare` only reports, for each dimension, whether the evidence was obtained
in the setting the question names ("match"), in a different one ("mismatch"), or whether one side does not say
("unspecified"). The rule the rest of Helios follows is: evidence with a mismatch is never presented as
support for the question; it is listed separately as evidence from a different context.

    python src/helios_context.py vocabulary
    python src/helios_context.py read "Does B2M loss in mouse melanoma cell lines reduce MHC class I protein?"
"""

from __future__ import annotations

import json
import re
import sys

FORMAT = "qhl-evidence-context/1"

# ------------------------------------------------------------------------------------------------ vocabulary
# Each dimension: allowed values with a one-line definition. Drafted contexts are validated against this.

VOCAB = {
    "cancer_type": {
        "melanoma": "cutaneous, uveal or mucosal melanoma",
        "lung": "non-small-cell or small-cell lung cancer",
        "breast": "breast cancer",
        "colorectal": "colon or rectal cancer",
        "pancreatic": "pancreatic cancer",
        "brain": "glioma, glioblastoma or other brain tumour",
        "kidney": "renal cell carcinoma",
        "bladder": "urothelial / bladder cancer",
        "prostate": "prostate cancer",
        "ovarian": "ovarian cancer",
        "gastroesophageal": "gastric, oesophageal or gastro-oesophageal junction cancer",
        "liver": "hepatocellular or biliary cancer",
        "head_and_neck": "head and neck squamous cancer",
        "gynecologic_other": "endometrial, cervical or other gynaecologic cancer",
        "leukemia": "acute or chronic leukaemia, myelodysplasia",
        "lymphoma": "Hodgkin or non-Hodgkin lymphoma",
        "myeloma": "multiple myeloma",
        "sarcoma": "bone or soft-tissue sarcoma",
        "pediatric_solid": "neuroblastoma or another childhood solid tumour",
        "skin_non_melanoma": "Merkel cell, squamous or basal cell skin cancer",
        "other_cancer": "one cancer type not listed above",
        "multiple_cancers": "several cancer types analysed together (pan-cancer)",
        "not_cancer_specific": "general biology or method; not tied to a cancer type",
    },
    "evidence_system": {
        "human_patients": "measurements or outcomes in people with cancer (including their tissue or blood)",
        "human_healthy_donors": "people without cancer, or their cells",
        "human_cells_ex_vivo": "cells taken from people and tested or expanded in the laboratory",
        "animal_model": "living animals (mouse or other), including tumours grown in them",
        "cell_line": "established cell lines grown in culture",
        "organoid_or_xenograft": "patient-derived organoids or patient-derived xenografts",
        "biochemical_in_vitro": "purified molecules, structures or cell-free assays",
        "computational": "analysis, simulation or prediction without new measurements of its own",
        "curated_knowledge": "a curated database or pathway resource",
        "mixed_systems": "more than one of the above contributed to the stated finding",
    },
    "species": {
        "human": "human", "mouse": "mouse", "other_animal": "another animal",
        "multiple": "more than one species", "not_applicable": "no organism (for example a purely computational method)",
    },
    "specimen": {
        "tumor_tissue": "solid tumour tissue (fresh, frozen or fixed)",
        "blood_cells": "blood cells, including peripheral blood mononuclear cells",
        "plasma_or_serum": "plasma or serum, including cell-free DNA",
        "lymph_node": "lymph node tissue",
        "bone_marrow": "bone marrow",
        "normal_tissue": "non-tumour tissue",
        "cultured_cells": "cells grown in culture (cell lines, organoids, expanded cells)",
        "other_body_fluid": "urine, effusions, cerebrospinal fluid, stool and so on",
        "multiple": "more than one specimen type contributed to the stated finding",
        "none_clinical_only": "no specimen: the finding is a clinical outcome",
        "not_stated": "the source does not say",
        "not_applicable": "no specimen is involved",
    },
    "collection_context": {
        "surgical_resection": "taken at surgery", "biopsy": "needle or incisional biopsy",
        "blood_draw": "venous blood sample or leukapheresis", "autopsy": "taken after death",
        "archival": "stored material collected for another purpose (for example archival fixed tissue)",
        "laboratory_model": "generated in the laboratory (culture, engineered cells, animal model)",
        "multiple": "more than one of the above", "not_stated": "the source does not say",
        "not_applicable": "no specimen is involved",
    },
    "tumor_site": {
        "primary": "primary tumour", "metastasis": "metastatic lesion",
        "primary_and_metastasis": "both, compared or combined",
        "not_stated": "the source does not say", "not_applicable": "no solid-tumour site is involved",
    },
    "immune_cell_source": {
        "tumor_infiltrating": "immune cells taken from the tumour",
        "peripheral_blood": "immune cells taken from blood",
        "lymph_node": "immune cells taken from a lymph node",
        "healthy_donor": "immune cells from people without cancer",
        "engineered_or_expanded": "T cells engineered or grown in the laboratory, source not the point",
        "animal": "immune cells of an animal model",
        "multiple": "more than one source, compared or combined",
        "not_stated": "immune cells were studied but the source does not say where they came from",
        "not_applicable": "the finding is not about immune cells",
    },
    "measurement_classes": {
        "dna_sequence": "DNA sequence, copy number or structure",
        "rna_expression": "RNA abundance, splicing or sequence",
        "protein_abundance": "protein amount, modification or location (mass spectrometry, antibody methods)",
        "hla_presented_peptides": "peptides eluted from HLA molecules (immunopeptidomics)",
        "epigenetic": "DNA methylation or chromatin state",
        "immune_cell_function": "what immune cells do (cytokine release, killing, proliferation, multimer binding)",
        "immune_cell_profile": "which immune cells are present (flow cytometry, receptor sequencing, cell counts)",
        "histology_or_imaging": "microscopy, pathology scoring or radiology",
        "clinical_outcome": "survival, recurrence, response or toxicity in patients",
        "functional_perturbation": "the effect of deliberately changing a gene, protein or treatment in a model",
        "computational_prediction": "a predicted quantity (for example predicted HLA binding)",
        "other_measurement": "a measurement not listed above",
    },
    "timing": {
        "baseline": "before the treatment in question, or in untreated disease",
        "on_treatment": "during treatment", "post_treatment": "after treatment",
        "at_progression": "at relapse, progression or acquired resistance",
        "longitudinal": "the same subjects measured at several times",
        "not_stated": "the source does not say", "not_applicable": "timing relative to treatment has no meaning here",
    },
    "observation_level": {
        "single_patient": "one person",
        "patient_series": "a few people reported individually (fewer than about 30)",
        "pooled_cohort": "a summary over a group of people or animals",
        "pooled_across_studies": "a summary over several studies (meta-analysis, review, pan-study resource)",
        "experimental_replicates": "repeated laboratory experiments",
        "not_applicable": "no individual observations (for example curated knowledge)",
    },
    "evidence_design": {
        "observational": "things were measured as they were; no one assigned the exposure",
        "interventional_randomized": "a randomised comparison in people",
        "interventional_single_arm": "people were given an intervention without a randomised comparison",
        "experimental_perturbation": "a laboratory experiment that changed one thing and looked at the effect",
        "methodological": "a test of how well a measurement or method works",
        "synthesis": "a review or meta-analysis of other studies",
        "curated_knowledge": "a curated database or pathway resource",
    },
    "finding_direction": {
        "positive": "the association, effect or phenomenon was observed",
        "negative": "it was looked for and not observed, or the method or treatment failed",
        "inconclusive": "mixed, underpowered or unresolved",
    },
}

DIMENSIONS = list(VOCAB)
LIST_DIMENSIONS = {"measurement_classes"}
# Free-text fields kept beside the controlled ones.
FREE_TEXT = ["cancer_subtype", "context_note"]

CAUSAL_DESIGNS = {"interventional_randomized", "experimental_perturbation"}
HUMAN_SYSTEMS = {"human_patients", "human_healthy_donors", "human_cells_ex_vivo"}
MODEL_SYSTEMS = {"animal_model", "cell_line", "organoid_or_xenograft", "biochemical_in_vitro"}

# Plain-English labels for the interface.
LABELS = {
    "cancer_type": "Cancer type", "evidence_system": "Studied in", "species": "Species", "specimen": "Specimen",
    "collection_context": "How collected", "tumor_site": "Primary or metastasis",
    "immune_cell_source": "Immune cells from", "measurement_classes": "What was measured", "timing": "When",
    "observation_level": "Individual or pooled", "evidence_design": "Kind of evidence",
    "finding_direction": "Finding",
}
VALUE_LABELS = {
    "human_patients": "patients", "human_healthy_donors": "healthy donors",
    "human_cells_ex_vivo": "human cells tested in the laboratory", "animal_model": "animal model",
    "cell_line": "cell lines", "organoid_or_xenograft": "patient-derived organoids or xenografts",
    "biochemical_in_vitro": "cell-free laboratory assay", "computational": "computational analysis",
    "curated_knowledge": "curated database", "mixed_systems": "several systems",
    "tumor_tissue": "tumour tissue", "blood_cells": "blood cells", "plasma_or_serum": "plasma or serum",
    "none_clinical_only": "none (clinical outcome)", "tumor_infiltrating": "the tumour",
    "peripheral_blood": "blood", "engineered_or_expanded": "engineered or expanded in the laboratory",
    "dna_sequence": "DNA", "rna_expression": "RNA", "protein_abundance": "protein",
    "hla_presented_peptides": "HLA-presented peptides", "immune_cell_function": "immune-cell function",
    "immune_cell_profile": "immune-cell profile", "histology_or_imaging": "histology or imaging",
    "clinical_outcome": "clinical outcome", "functional_perturbation": "effect of an experimental change",
    "computational_prediction": "computational prediction", "primary_and_metastasis": "primary and metastasis",
    "interventional_randomized": "randomised trial", "interventional_single_arm": "single-arm trial",
    "experimental_perturbation": "laboratory experiment", "pooled_cohort": "pooled over a cohort",
    "pooled_across_studies": "pooled over studies", "single_patient": "a single patient",
    "patient_series": "individual patients (small series)", "multiple_cancers": "several cancer types",
    "not_cancer_specific": "not cancer-specific",
}


def label(value):
    if isinstance(value, list):
        return ", ".join(label(v) for v in value)
    return VALUE_LABELS.get(value, str(value).replace("_", " "))


def is_causal(ctx):
    """Observational versus causal: only a randomised comparison or a controlled experiment supports cause."""
    return ctx.get("evidence_design") in CAUSAL_DESIGNS


def validate(ctx):
    """-> list of problems (empty when the context is well-formed)."""
    problems = []
    if not isinstance(ctx, dict):
        return ["context is not an object"]
    for dim in DIMENSIONS:
        if dim not in ctx:
            problems.append(f"missing {dim}")
            continue
        v = ctx[dim]
        if dim in LIST_DIMENSIONS:
            if not isinstance(v, list) or not v:
                problems.append(f"{dim} must be a non-empty list")
            else:
                problems += [f"{dim}: unknown value {x!r}" for x in v if x not in VOCAB[dim]]
        elif v not in VOCAB[dim]:
            problems.append(f"{dim}: unknown value {v!r}")
    extra = [k for k in ctx if k not in DIMENSIONS and k not in FREE_TEXT]
    if extra:
        problems.append("unknown keys " + ",".join(sorted(extra)))
    if problems:
        return problems
    # Cross-field consistency: combinations that cannot both be true.
    es, sp = ctx["evidence_system"], ctx["species"]
    if es in HUMAN_SYSTEMS and sp not in ("human", "multiple"):
        problems.append("human evidence system with non-human species")
    if es == "animal_model" and sp == "human":
        problems.append("animal model with species human")
    if es == "curated_knowledge" and ctx["evidence_design"] != "curated_knowledge":
        problems.append("curated knowledge system needs curated_knowledge design")
    if ctx["evidence_design"].startswith("interventional") and es not in ("human_patients", "mixed_systems"):
        problems.append("interventional design is reserved for studies in patients")
    if ctx["specimen"] == "none_clinical_only" and ctx["measurement_classes"] != ["clinical_outcome"]:
        problems.append("specimen none_clinical_only needs measurement_classes [clinical_outcome]")
    return problems


# -------------------------------------------------------------------------------- reading a question's context
# Patterns are deliberately literal: a dimension is set only when the question names it.

def _rx(*words):
    return re.compile(r"(?<![a-z0-9])(?:" + "|".join(words) + r")(?![a-z0-9])", re.I)


QUESTION_CUES = {
    "species": [
        ("mouse", _rx(r"mouse", r"mice", r"murine", r"syngeneic", r"transgenic mice", r"mouse models?")),
        ("other_animal", _rx(r"rats?", r"zebrafish", r"non-?human primates?", r"macaques?", r"dogs?", r"canine")),
        ("human", _rx(r"humans?", r"patients?", r"people", r"women", r"men", r"children", r"clinical trials?",
                      r"participants", r"donors?", r"individuals", r"survivors")),
    ],
    "evidence_system": [
        ("cell_line", _rx(r"cell lines?", r"in vitro", r"cultured cells?", r"in culture", r"hela", r"k562")),
        ("organoid_or_xenograft", _rx(r"organoids?", r"xenografts?", r"pdx")),
        ("animal_model", _rx(r"mice", r"mouse models?", r"murine models?", r"animal models?", r"in vivo", r"syngeneic",
                             r"tumou?r-?bearing", r"rats", r"zebrafish", r"macaques?", r"transgenic mouse")),
        ("human_healthy_donors", _rx(r"healthy (?:donors?|volunteers?|individuals|people|controls?)")),
        ("human_patients", _rx(r"patients?", r"clinical trials?", r"randomi[sz]ed", r"cohorts?", r"people with",
                               r"survivors", r"phase (?:1|2|3|i|ii|iii) ")),
        ("computational", _rx(r"in silico", r"predicted", r"prediction algorithms?", r"computational(?:ly)?")),
    ],
    "specimen": [
        ("plasma_or_serum", _rx(r"plasma", r"serum", r"cell-free dna", r"cfdna", r"ctdna", r"circulating tumou?r dna",
                                r"liquid biops(?:y|ies)")),
        ("blood_cells", _rx(r"pbmcs?", r"peripheral blood", r"blood", r"circulating (?:t|immune|b|nk) cells?")),
        ("lymph_node", _rx(r"lymph nodes?", r"draining nodes?")),
        ("bone_marrow", _rx(r"bone marrow")),
        ("cultured_cells", _rx(r"cell lines?", r"cultured cells?", r"organoids?", r"in culture")),
        ("normal_tissue", _rx(r"normal tissues?", r"adjacent normal", r"healthy tissues?")),
        ("tumor_tissue", _rx(r"tumou?r tissues?", r"tumou?r biops(?:y|ies)", r"tumou?r samples?", r"resected tumou?rs?",
                             r"tumou?r specimens?", r"ffpe", r"tumou?r sections?", r"biops(?:y|ies)",
                             r"tumou?r regions?", r"lesions?")),
    ],
    "tumor_site": [
        ("primary_and_metastasis", _rx(r"primary (?:tumou?rs? )?(?:and|versus|vs\.?|or|with) (?:their )?(?:matched )?metasta\w+",
                                       r"metasta\w+ (?:and|versus|vs\.?|or) (?:the |their )?primar\w+")),
        ("metastasis", _rx(r"metastas[ei]s", r"metastatic (?:lesions?|sites?|deposits?|tumou?rs?|samples?)")),
        ("primary", _rx(r"primary tumou?rs?", r"primary lesions?", r"primary site")),
    ],
    "immune_cell_source": [
        ("tumor_infiltrating", _rx(r"tils?", r"tumou?r-?infiltrating", r"intratumou?ral (?:t|immune|cd8|cd4) ?\+? ?(?:t )?cells?",
                                   r"infiltrating lymphocytes?")),
        ("peripheral_blood", _rx(r"pbmcs?", r"peripheral blood", r"circulating (?:t|cd8|cd4|immune) ?\+? ?(?:t )?cells?",
                                 r"blood-derived", r"in (?:the )?blood")),
        ("lymph_node", _rx(r"lymph nodes?", r"draining nodes?")),
        ("healthy_donor", _rx(r"healthy donors?", r"healthy volunteers?")),
        ("engineered_or_expanded", _rx(r"car[- ]?t", r"tcr-?engineered", r"tcr-?t", r"engineered t cells?",
                                       r"transduced t cells?")),
    ],
    "measurement_classes": [
        ("hla_presented_peptides", _rx(r"immunopeptidom\w+", r"hla ligandom\w+", r"eluted (?:peptides?|ligands?)",
                                       r"hla-?bound peptides?", r"presented peptides?", r"mhc-?bound peptides?")),
        ("rna_expression", _rx(r"rna", r"mrna", r"transcripts?", r"transcriptom\w+", r"rna-?seq", r"gene expression",
                               r"transcript (?:level|abundance)s?", r"scrna-?seq")),
        ("protein_abundance", _rx(r"proteins?", r"proteom\w+", r"mass spectrometry",
                                  r"immunohistochemi\w+", r"ihc", r"western blots?", r"phosphoproteom\w+")),
        ("dna_sequence", _rx(r"dna", r"exome", r"whole-?genome", r"mutations? (?:calls?|calling|burden)", r"copy number",
                             r"sequencing panels?", r"tmb", r"tumou?r mutational burden", r"germline")),
        ("epigenetic", _rx(r"methylation", r"chromatin", r"histone", r"atac-?seq", r"epigenetic\w*")),
        ("immune_cell_function", _rx(r"elispot", r"cytokine (?:release|secretion|production)", r"killing", r"cytotoxic\w*",
                                     r"multimers?", r"tetramers?", r"t-?cell respons\w+", r"reactiv\w+", r"immunogenic\w*",
                                     r"proliferat\w+", r"interferon-?(?:gamma|γ) (?:release|secretion|production)")),
        ("immune_cell_profile", _rx(r"flow cytometry", r"tcr (?:repertoire|sequencing|clonality)", r"immune infiltrat\w+",
                                    r"cell (?:counts?|fractions?|densit\w+)", r"mass cytometry", r"cytof")),
        ("histology_or_imaging", _rx(r"histolog\w+", r"patholog\w+ (?:scor\w+|review)", r"imaging", r"radiograph\w+",
                                     r"\bct scans?", r"mri", r"pet")),
        ("clinical_outcome", _rx(r"surviv\w+", r"recurrence", r"relapse-?free", r"progression-?free", r"response rates?",
                                 r"objective responses?", r"clinical (?:benefit|outcomes?|responses?)", r"toxicit\w+",
                                 r"adverse events?", r"mortality", r"prognos\w+")),
        ("computational_prediction", _rx(r"predicted (?:binding|affinity|neoantigens?|epitopes?)", r"in silico",
                                         r"binding predictions?", r"prediction algorithms?")),
    ],
    "timing": [
        ("at_progression", _rx(r"at (?:relapse|progression|recurrence)", r"acquired resistance", r"after relapse",
                               r"resistant (?:tumou?rs?|lesions?) (?:that )?(?:emerg|aris)\w+")),
        ("on_treatment", _rx(r"on-?treatment", r"during (?:treatment|therapy)")),
        ("post_treatment", _rx(r"post-?treatment", r"after (?:treatment|therapy|vaccination|surgery)")),
        ("baseline", _rx(r"baseline", r"pre-?treatment", r"before (?:treatment|therapy|vaccination)",
                         r"treatment-?na[iï]ve", r"untreated")),
        ("longitudinal", _rx(r"longitudinal\w*", r"serial (?:samples?|biops\w+)", r"over time")),
    ],
    "observation_level": [
        ("single_patient", _rx(r"a single patient", r"one patient", r"case report", r"this patient", r"an individual patient")),
        ("pooled_across_studies", _rx(r"meta-?analys[ei]s", r"pooled analys[ei]s", r"across (?:studies|trials)")),
    ],
    "evidence_design": [
        ("interventional_randomized", _rx(r"randomi[sz]ed", r"phase (?:3|iii) trials?", r"placebo")),
        ("experimental_perturbation", _rx(r"knock-?outs?", r"knock-?downs?", r"crispr", r"delet(?:ed|ion) of", r"overexpress\w+",
                                          r"ablat\w+")),
    ],
}

CANCER_CUES = [
    ("melanoma", _rx(r"melanomas?", r"uveal")),
    ("lung", _rx(r"lung", r"nsclc", r"sclc", r"non-?small[- ]cell", r"small[- ]cell")),
    ("breast", _rx(r"breast", r"triple-?negative", r"tnbc")),
    ("colorectal", _rx(r"colorectal", r"colon", r"rectal", r"crc")),
    ("pancreatic", _rx(r"pancrea\w+", r"pdac")),
    ("brain", _rx(r"gliomas?", r"glioblastomas?", r"gbm", r"brain tumou?rs?", r"medulloblastomas?")),
    ("kidney", _rx(r"renal", r"kidney", r"rcc")),
    ("bladder", _rx(r"bladder", r"urothelial")),
    ("prostate", _rx(r"prostate")),
    ("ovarian", _rx(r"ovarian", r"ovary")),
    ("gastroesophageal", _rx(r"gastric", r"stomach", r"o?esophag\w+", r"gastro-?o?esophageal")),
    ("liver", _rx(r"hepatocellular", r"liver cancer", r"hcc", r"cholangiocarcinoma", r"biliary")),
    ("head_and_neck", _rx(r"head and neck", r"hnscc", r"oropharyn\w+", r"nasopharyn\w+")),
    ("gynecologic_other", _rx(r"endometrial", r"cervical", r"uterine")),
    ("leukemia", _rx(r"leuk[ae]+mias?", r"aml", r"cll", r"cml", r"myelodysplas\w+")),
    ("lymphoma", _rx(r"lymphomas?", r"dlbcl", r"hodgkin")),
    ("myeloma", _rx(r"myelomas?")),
    ("sarcoma", _rx(r"sarcomas?", r"osteosarcoma")),
    ("pediatric_solid", _rx(r"neuroblastomas?", r"wilms", r"pa?ediatric solid")),
    ("skin_non_melanoma", _rx(r"merkel", r"basal cell carcinoma", r"cutaneous squamous")),
    ("multiple_cancers", _rx(r"pan-?cancer", r"across (?:cancer|tumou?r) types", r"tumou?r-?agnostic", r"tissue-?agnostic")),
]


def read_question(text):
    """Read the context a free-text question names. -> {dimension: [values named]}; absent = not named."""
    out = {}
    t = " " + (text or "") + " "
    cancers = [name for name, rx in CANCER_CUES if rx.search(t)]
    if cancers:
        out["cancer_type"] = cancers
    for dim, cues in QUESTION_CUES.items():
        found = [val for val, rx in cues if rx.search(t)]
        if dim in ("tumor_site",) and "primary_and_metastasis" in found:
            found = ["primary_and_metastasis"]
        if dim == "species" and "human" in found and len(found) > 1:
            # "in patients and in mice" names both; keep both.
            pass
        if found:
            out[dim] = found
    # "blood" as an immune-cell source and as a specimen are the same cue; a tumour-infiltrate cue wins for cells.
    return out


# ----------------------------------------------------------------------------------------------- applicability
# Values that mean "the claim covers more than one setting" or "does not say": never a mismatch.
_OPEN = {"multiple", "mixed_systems", "not_stated", "not_applicable", "multiple_cancers", "not_cancer_specific",
         "primary_and_metastasis", "other_cancer"}
_HUMAN_OK = {"human_patients", "human_cells_ex_vivo", "human_healthy_donors"}
COMPARED = ["cancer_type", "species", "evidence_system", "specimen", "tumor_site", "immune_cell_source",
            "measurement_classes", "timing"]
# A mismatch on one of these makes the evidence "from a different context".
HARD = ["cancer_type", "species", "evidence_system", "specimen", "tumor_site", "immune_cell_source",
        "measurement_classes"]


def _one(dim, asked, have):
    """asked: list of values the question names; have: the claim's value (or list)."""
    if not asked:
        return "unspecified"
    have_list = have if isinstance(have, list) else [have]
    if any(h in asked for h in have_list):
        return "match"
    if dim == "tumor_site" and "primary_and_metastasis" in asked and have in ("primary", "metastasis"):
        return "match"
    if dim == "evidence_system":
        # "patients" in a question is satisfied by any human system; a named model system is not.
        if "human_patients" in asked and have in _HUMAN_OK:
            return "match"
        if have == "computational" or have == "curated_knowledge":
            return "unspecified"
    if dim == "specimen":
        if have == "none_clinical_only":
            return "unspecified"
        if "blood_cells" in asked and have == "plasma_or_serum" or "plasma_or_serum" in asked and have == "blood_cells":
            return "mismatch"
    if dim == "measurement_classes":
        # A claim that does not include the asked-for kind of measurement is a different measurement.
        return "mismatch"
    if all(h in _OPEN for h in have_list):
        return "unspecified"
    return "mismatch"


def compare(question_ctx, claim_ctx):
    """-> {"by_dimension": {dim: match|mismatch|unspecified}, "mismatches": [...], "matches": [...],
           "applies": bool}. `applies` is False as soon as one HARD dimension mismatches."""
    by = {}
    for dim in COMPARED:
        by[dim] = _one(dim, (question_ctx or {}).get(dim), (claim_ctx or {}).get(dim))
    mism = [d for d in COMPARED if by[d] == "mismatch"]
    return {"by_dimension": by, "mismatches": mism, "matches": [d for d in COMPARED if by[d] == "match"],
            "applies": not any(d in HARD for d in mism)}


def describe_mismatch(dim, question_ctx, claim_ctx):
    asked = (question_ctx or {}).get(dim) or []
    have = (claim_ctx or {}).get(dim)
    return f"{LABELS[dim].lower()}: the question names {label(asked)}; this evidence is from {label(have)}"


def summary_line(ctx):
    """One line describing where a claim's evidence comes from."""
    parts = [label(ctx["evidence_system"])]
    if ctx.get("cancer_type") not in (None, "not_cancer_specific"):
        sub = ctx.get("cancer_subtype")
        parts.append(label(ctx["cancer_type"]) + (f" ({sub})" if sub else ""))
    if ctx.get("specimen") not in (None, "not_applicable", "not_stated"):
        s = label(ctx["specimen"])
        if ctx.get("tumor_site") in ("primary", "metastasis", "primary_and_metastasis"):
            s += f", {label(ctx['tumor_site'])}"
        parts.append(s)
    if ctx.get("immune_cell_source") not in (None, "not_applicable", "not_stated"):
        parts.append("immune cells from " + label(ctx["immune_cell_source"]))
    parts.append("measured: " + label(ctx.get("measurement_classes", [])))
    parts.append(label(ctx["observation_level"]))
    parts.append(("causal test: " if is_causal(ctx) else "") + label(ctx["evidence_design"]))
    return "; ".join(parts)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["vocabulary"]:
        print(json.dumps({"format": FORMAT, "dimensions": VOCAB, "free_text": FREE_TEXT}, indent=1))
        return 0
    if argv[:1] == ["read"] and len(argv) > 1:
        print(json.dumps(read_question(" ".join(argv[1:])), indent=1))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
