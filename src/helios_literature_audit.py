#!/usr/bin/env python3
"""helios_literature_audit: a reproducible, corpus-wide EXTRACTION-QUALITY audit of evidence library 2.

What this is, and is not
------------------------
This is an *automated* scan that re-derives, from each claim's committed text and context, a set of
heuristic findings about how counts and vaccine-response phenomena were extracted. It is deterministic
(no network, no encoder, NumPy not even required) and re-runnable, so the same library always yields the
same report.

It is **separate from, and does not replace, the human-reviewed accuracy** recorded in the library's
``counts.new_claims_independent_review`` block. Those are judgements by a reviewer about whether each
claim's statement is supported by its source. The findings here are mechanical flags — e.g. "this number
is a sample count, not a patient count" or "this wording mentions vaccination but no recognition assay is
recorded, so no response label is asserted" — meant to catch systematic extraction mistakes and to be
reviewed by a scientist, not to assert that a claim is right or wrong.

The two defects that motivated it
---------------------------------
* PMID 42981429 — ~150,000 tumour RNA-seq *samples* must not be read as 150,000 individual *patients*.
* PMID 29033130 — a nivolumab mutation/neoantigen-load study (bulk immune-cell profile, no recognition
  assay, not a vaccine) must not carry vaccine-specific recognition/reactivity labels.

Both are now corrected in :mod:`helios_evidence2` (``_study_counts`` / ``response_phenomena``); this audit
confirms the corrections hold corpus-wide and surfaces any remaining ambiguous *stored text* without
mutating the hash-pinned, verified corpus.

Usage
-----
    python src/helios_literature_audit.py                 # audit the committed library, print summary
    python src/helios_literature_audit.py --write         # also write extraction-quality-audit.json
    python src/helios_literature_audit.py --library PATH   # audit a specific library.json
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_LIBRARY = ROOT / "experiments" / "evidence-library-2" / "library.json"
DEFAULT_OUT = ROOT / "experiments" / "evidence-library-2" / "extraction-quality-audit.json"

FORMAT = "qhl-extraction-quality-audit/1"

_INT = r"\d{1,3}(?:,\d{3})+|\d{1,7}"
_SPECIMEN = r"(?:tumou?rs?|tissues?|samples?|specimens?|biopsies|biopsy|lesions?|sequences?|reads?|wells?)"
# The exact adjectival pattern that makes a sample count look like a patient count.
_PATIENT_ADJ_SPECIMEN = re.compile(
    rf"\b({_INT})\s+patients?\s+(?:[a-z][a-z-]*\s+){{0,3}}?{_SPECIMEN}\b", re.I)
# Vaccine-response wording that, on its own, must not create a response label.
_VACCINE_WORDS = ("pre-existing", "preexisting", "post-vaccination", "postvaccination", "vaccine-induced",
                  "after vaccination", "following vaccination", "newly detected", "de novo", "boosted",
                  "amplified", "spontaneous recognition")
_RECOGNITION_CLASSES = {"immune_cell_function", "hla_presented_peptides"}


def _load_claims(library_path):
    data = json.loads(Path(library_path).read_text(encoding="utf-8"))
    return data.get("claims", []), data


def _claim_text(claim):
    return " ".join([claim.get("statement", ""), claim.get("quote", "")]).lower()


def audit_claims(claims, evidence_mod=None):
    """Return a deterministic findings dict for a list of claims. ``evidence_mod`` is :mod:`helios_evidence2`
    (imported lazily by the caller) so the audit re-uses the shipped counters/taggers rather than copies."""
    he = evidence_mod
    number_is_samples_not_patients = []
    vaccine_wording_without_recognition_assay = []
    profile_only_no_response_label = []
    count_type_present = {"patients": 0, "samples": 0, "specimens": 0, "observations": 0,
                          "cell_lines": 0, "models": 0}
    _BASELINE_OR_LONGITUDINAL = ("baseline", "pre-existing", "preexisting", "longitudinal", "on-therapy",
                                 "on therapy", "during therapy", "post-treatment")

    for c in sorted(claims, key=lambda x: x.get("id", "")):
        cid = c.get("id")
        pmid = (c.get("source") or {}).get("pmid")
        sp = c.get("study_population") or ""
        ctx = c.get("context") or {}
        mclasses = set(ctx.get("measurement_classes") or [])

        # A) A number that is a specimen count dressed as a patient count ("150,000 patient tumour samples").
        m = _PATIENT_ADJ_SPECIMEN.search(sp)
        if m:
            n = int(m.group(1).replace(",", ""))
            parsed = he._study_counts(c) if he else {}
            number_is_samples_not_patients.append({
                "id": cid, "pmid": pmid, "study_population": sp,
                "number": n,
                "head_noun": "specimen/sample (the word 'patient' is adjectival here)",
                "parsed_patients": parsed.get("patients"),
                "parsed_samples": parsed.get("samples"),
                "note": "Reported as a sample/specimen count, never as a patient count.",
            })

        # B) Vaccine-response wording present, but no recognition assay → no response label is asserted.
        text = _claim_text(c)
        if any(w in text for w in _VACCINE_WORDS) and not (mclasses & _RECOGNITION_CLASSES):
            tags = he.response_phenomena(c) if he else []
            vaccine = [t for t in tags if t != "clinical_outcome"]
            vaccine_wording_without_recognition_assay.append({
                "id": cid, "pmid": pmid,
                "measurement_classes": sorted(mclasses),
                "asserted_response_labels": vaccine,
                "note": ("No functional recognition/reactivity assay is recorded, so no vaccine-specific "
                         "response label is asserted from this wording." if not vaccine else
                         "WARNING: a response label is still asserted without a recognition assay — review."),
            })

        # C) Bulk immune-cell PROFILE with baseline / longitudinal framing and no recognition assay. This is the
        # PMID 29033130 defect class: the old extractor could read "baseline"/longitudinal timing on a profile
        # (or genomics) study as pre-existing / post-vaccination T-cell recognition. No response label is now
        # asserted for these; they are listed so a scientist can confirm none should be.
        if "immune_cell_profile" in mclasses and not (mclasses & _RECOGNITION_CLASSES) and (
                ctx.get("timing") in ("baseline", "longitudinal", "on_treatment", "post_treatment")
                or any(w in text for w in _BASELINE_OR_LONGITUDINAL)):
            tags = he.response_phenomena(c) if he else []
            vaccine = [t for t in tags if t != "clinical_outcome"]
            profile_only_no_response_label.append({
                "id": cid, "pmid": pmid, "timing": ctx.get("timing"),
                "measurement_classes": sorted(mclasses),
                "asserted_response_labels": vaccine,
                "note": ("Bulk immune-cell profile, no recognition assay: no vaccine-specific response label is "
                         "asserted." if not vaccine else
                         "WARNING: a response label is still asserted on a profile-only study — review."),
            })

        # D) Count-type coverage, so a reader can see how many claims report each kind.
        if he:
            for k, v in he._study_counts(c).items():
                if v is not None:
                    count_type_present[k] += 1

    return {
        "format": FORMAT,
        "about": ("Automated, deterministic extraction-quality heuristics over evidence library 2. These are "
                  "mechanical flags for scientist review, NOT an accuracy judgement and NOT a substitute for the "
                  "human-reviewed accuracy recorded in the library's counts.new_claims_independent_review block."),
        "n_claims": len(claims),
        "findings": {
            "number_is_samples_not_patients": number_is_samples_not_patients,
            "vaccine_wording_without_recognition_assay": vaccine_wording_without_recognition_assay,
            "profile_only_no_response_label": profile_only_no_response_label,
        },
        "summary": {
            "claims_with_a_sample_count_mistakable_for_patients": len(number_is_samples_not_patients),
            "claims_with_vaccine_wording_but_no_recognition_assay": len(vaccine_wording_without_recognition_assay),
            "profile_only_baseline_or_longitudinal_studies": len(profile_only_no_response_label),
            "response_labels_still_asserted_without_recognition_assay": sum(
                1 for x in (vaccine_wording_without_recognition_assay + profile_only_no_response_label)
                if x["asserted_response_labels"]),
            "count_type_coverage": count_type_present,
        },
    }


def run(library_path=DEFAULT_LIBRARY):
    sys.path.insert(0, str(ROOT / "src"))
    import helios_evidence2 as he  # noqa: E402  (deferred so the module imports with no deps)
    claims, _data = _load_claims(library_path)
    return audit_claims(claims, evidence_mod=he)


def main(argv=None):
    p = argparse.ArgumentParser(description="Reproducible extraction-quality audit of evidence library 2.")
    p.add_argument("--library", default=str(DEFAULT_LIBRARY))
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p.add_argument("--write", action="store_true", help="write the audit JSON to --out")
    a = p.parse_args(argv)
    report = run(a.library)
    print(json.dumps(report["summary"], indent=2))
    assert report["summary"]["response_labels_still_asserted_without_recognition_assay"] == 0, \
        "a vaccine-response label is asserted without a recognition assay — extraction fix regressed"
    if a.write:
        Path(a.out).write_text(json.dumps(report, indent=1, sort_keys=False) + "\n", encoding="utf-8")
        print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
