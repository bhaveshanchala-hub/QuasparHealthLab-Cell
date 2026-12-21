"""Three targets, side by side, from the record stored with one evidence revision.

Which three targets should a researcher review first? The case table orders candidates and the draft
holds a shortlist; this module answers the next question — what actually stands behind each of them,
and what would change by swapping one out.

What a target is here
---------------------
A candidate row names a variant, a transcript, an allele and an epitope. The measurements a
researcher weighs are not all at that grain: a predicted affinity belongs to the allele-and-epitope
row, while the tumour and matched-normal read counts, the gene-level RNA and the variant-specific RNA
belong to the **variant**. Three rows that are three transcripts or three alleles of one variant are
therefore one assay target, not three, and counting them as three would show the same measurement
three times and call it agreement. Targets here are distinct variants; every underlying row is kept
and named, never dropped.

What is read, and what is not
-----------------------------
Everything comes from the reconciliation record written when the files were opened, verified against
the digest stored with it. Nothing is recomputed from the files and nothing is inferred:

  * predicted and measured stay apart. A predicted affinity and a predicted percentile are two
    predictions in two units, and neither is a measurement of anything.
  * measured surface presentation, T-cell recognition, direct tumour recognition and killing are not
    in this input profile at all. They are reported as not present in these files, never as negative.
  * DNA read counts name which sample they came from, and whether the matched normal was blood or
    tissue, because a blood normal is not an organ expression baseline.
  * a disagreement between two files keeps both readings and both source rows.
  * a value a file did not carry reads "not reported in these files".

Nothing here scores, ranks or predicts a response. The ordering explained by `why_this_target` is the
one the case already uses; this module reads it and says what it is, and changes no order.
"""
from collections import OrderedDict
from decimal import Decimal

import processed_intake as processed

REVIEW = "helios-candidate-comparison/1"

# How many distinct assay targets a comparison holds. Three is what a researcher is asked to choose,
# and the number the shortlist is scored at.
SLOTS = 3

# The measured assays a researcher weighing a candidate would want, and whether this input profile
# carries them at all. Absent is absent: none of these is ever read as a negative result.
ASSAYS_NOT_IN_PROFILE = (
    ("surface_presentation", "Measured surface presentation",
     "An eluted-ligand or immunopeptidomics measurement. This profile reads no such file."),
    ("t_cell_recognition", "T-cell recognition",
     "An ELISPOT, multimer or equivalent assay against the peptide. This profile reads no such file."),
    ("tumor_recognition", "Direct tumour recognition",
     "Recognition of the patient's own tumour cells by their own T cells. This profile reads no "
     "such file."),
    ("killing", "Killing",
     "A cytotoxicity measurement. This profile reads no such file."),
    ("post_vaccination", "After vaccination",
     "A paired baseline and follow-up assay. This profile reads one time point as confirmed at "
     "import, and cannot separate a new response from an amplified one."),
)

NORMAL_WORDS = {"blood_cell_dna": "blood cell DNA",
                "matched_normal_tissue_dna": "matched normal tissue DNA"}
NOT_REPORTED = "not reported in these files"


def _num(value):
    """A number the record wrote as text, or None. Comparisons are numeric, never textual."""
    if value is None or value == "":
        return None
    try:
        return Decimal(str(value))
    except Exception:                                                            # noqa: BLE001
        return None


def target_key(row):
    """The variant a candidate row belongs to. Measurements of the tumour attach here."""
    return (row["chromosome"], row["position"], row["reference"], row["alternate"])


def target_label(key):
    chrom, position, ref, alt = key
    return f"{chrom}:{position} {ref}>{alt}"


def _value(number, units, where=None):
    """One reading, with its unit and where it came from, or an explicit absence."""
    present = number is not None
    return OrderedDict([
        ("reported", present),
        ("value", None if not present else str(number)),
        ("units", units if present else None),
        ("source", where if present else None),
        ("text", NOT_REPORTED if not present else
                 (f"{number} {units}" if units else str(number))),
    ])


def _dna(rows, manifest):
    """Tumour and matched-normal read counts for one variant, each naming its own sample.

    The counts are a property of the variant, so every candidate row of that variant carries the
    same pair; they are reported once here rather than once per row.
    """
    first = rows[0]
    normal_kind = NORMAL_WORDS.get(manifest.get("normal_source"), manifest.get("normal_source"))
    return OrderedDict([
        ("tumor_sample", manifest.get("tumor_dna")),
        ("tumor_ref_reads", first.get("tumor_dna_ref_reads")),
        ("tumor_alt_reads", first.get("tumor_dna_alt_reads")),
        ("normal_sample", manifest.get("normal_dna")),
        ("normal_source", manifest.get("normal_source")),
        ("normal_source_text", normal_kind),
        ("normal_ref_reads", first.get("normal_dna_ref_reads")),
        ("normal_alt_reads", first.get("normal_dna_alt_reads")),
        ("source", (first.get("sources") or {}).get("variant")),
        # The matched normal says whether the variant is somatic in this specimen. It says nothing
        # about what a healthy organ expresses, and blood DNA is not an expression baseline at all.
        ("note", f"The matched normal is {normal_kind}." if normal_kind else None),
    ])


def _rna(rows):
    """Gene-level RNA and variant-specific RNA, kept apart because they are different measurements.

    Two candidates can carry the same gene-level number and disagree completely on whether the
    mutant allele itself was seen in RNA. That difference is the point of showing both.
    """
    first = rows[0]
    gene = _value(_num(first.get("gene_expression")), first.get("gene_expression_units"),
                  (first.get("sources") or {}).get("expression"))
    gene["call"] = first.get("gene_expressed_call")
    gene["call_text"] = {None: "no call in the file", "yes": "called expressed",
                         "no": "called not expressed"}.get(first.get("gene_expressed_call"),
                                                           first.get("gene_expressed_call"))
    depth = _num(first.get("variant_rna_depth"))
    fraction = _num(first.get("variant_rna_fraction"))
    variant = OrderedDict([
        ("depth", _value(depth, "reads")),
        ("fraction", _value(fraction, "of reads")),
        ("reported", depth is not None or fraction is not None),
        ("source", (first.get("sources") or {}).get("candidate")),
    ])
    if depth is not None and fraction is not None:
        variant["text"] = f"{fraction} of {depth} reads carry the variant"
    elif depth is not None:
        variant["text"] = f"{depth} reads, with no fraction reported"
    else:
        variant["text"] = NOT_REPORTED
    return OrderedDict([("gene_level", gene), ("variant_specific", variant)])


def _predicted(rows, manifest):
    """One entry per underlying candidate row: a prediction belongs to an allele and an epitope."""
    out = []
    for row in rows:
        out.append(OrderedDict([
            ("candidate_id", row["candidate_id"]),
            ("row", row["row"]),
            ("transcript", row["transcript"]),
            ("allele", row["allele"]),
            ("epitope_length", row.get("epitope_length")),
            ("protein_change", row.get("protein_change")),
            ("affinity", _value(_num(row.get("predicted_affinity")),
                                row.get("predicted_affinity_units"),
                                (row.get("sources") or {}).get("candidate"))),
            # A percentile is a rank among this predictor's own output. It is not a concentration
            # and is never shown in the affinity's units.
            ("percentile", _value(_num(row.get("predicted_percentile")),
                                  row.get("predicted_percentile_units"),
                                  (row.get("sources") or {}).get("candidate"))),
            ("predictor", row.get("predictor")),
            ("predictor_version", row.get("predictor_version")),
        ]))
    return OrderedDict([
        ("rows", out),
        ("predictor", manifest.get("predictor")),
        ("predictor_version", manifest.get("predictor_version")),
        ("binding_units", manifest.get("binding_units")),
        ("note", "A predicted affinity and a predicted percentile are two different quantities in two "
                 "different units. Neither is a measurement, and neither is derived from the other."),
    ])


def _ordering(rows, every_row, manifest):
    """Where this target sits in the order the case already uses, and why.

    The order is by predicted affinity in the unit the case confirmed, strongest first, which is the
    default this build ships. A row with no affinity has no place in that order and is said to have
    none rather than being put last as if it had been measured and found weak.
    """
    scored = sorted(((_num(r.get("predicted_affinity")), r["candidate_id"]) for r in every_row
                     if _num(r.get("predicted_affinity")) is not None), key=lambda p: (p[0], p[1]))
    places = {cid: n for n, (_v, cid) in enumerate(scored, start=1)}
    best, place = None, None
    for row in rows:
        value = _num(row.get("predicted_affinity"))
        if value is not None and (best is None or value < best):
            best, place = value, places.get(row["candidate_id"])
    return OrderedDict([
        ("rule", "predicted affinity, strongest first"),
        ("units", manifest.get("binding_units")),
        ("strongest_prediction", None if best is None else str(best)),
        ("place", place),
        ("of", len(scored)),
        ("unranked", best is None),
        ("text", (f"{best} {manifest.get('binding_units')}, {place} of {len(scored)} candidate rows "
                  f"with a predicted affinity" if best is not None else
                  "no predicted affinity, so this target has no place in the binding order")),
        ("model", None),
        ("model_text", "No learned model contributed to this order."),
    ])


def _missing(target):
    """What a researcher asked for and these files did not carry, named once per target."""
    gaps = []
    if not target["rna"]["gene_level"]["reported"]:
        gaps.append("gene-level tumour RNA")
    if not target["rna"]["variant_specific"]["reported"]:
        gaps.append("variant-specific RNA depth and fraction")
    if not any(r["affinity"]["reported"] for r in target["predicted"]["rows"]):
        gaps.append("a predicted affinity")
    if not any(r["percentile"]["reported"] for r in target["predicted"]["rows"]):
        gaps.append("a predicted percentile")
    if target["dna"]["tumor_alt_reads"] is None:
        gaps.append("tumour DNA read counts")
    return gaps


def compare(ledger, candidate_ids, slots=SLOTS):
    """Up to `slots` distinct assay targets from one stored reconciliation record.

    `candidate_ids` is the shortlist, in the researcher's own order. Rows belonging to a variant that
    is already shown are folded into it and listed under `merged`, with the reason; an id the record
    does not hold is listed under `not_found`. Neither is silently dropped.
    """
    if not isinstance(ledger, dict) or not ledger.get("candidates"):
        raise processed.ProfileError(
            "This revision has no reconciliation record behind it, so there is nothing to compare. "
            "A case opened as a candidate table carries the table only.")
    if not isinstance(candidate_ids, (list, tuple)):
        raise processed.ProfileError("Comparing targets needs a list of candidate identifiers.")
    manifest = ledger["manifest"]
    every_row = ledger["candidates"]
    by_id = {row["candidate_id"]: row for row in every_row}
    by_target = OrderedDict()
    for row in every_row:
        by_target.setdefault(target_key(row), []).append(row)

    targets, merged, not_found, seen = [], [], [], set()
    for wanted in candidate_ids:
        row = by_id.get(wanted)
        if row is None:
            not_found.append(OrderedDict([
                ("candidate_id", wanted),
                ("why", "This identifier is not in the record stored with this revision.")]))
            continue
        key = target_key(row)
        if key in seen:
            merged.append(OrderedDict([
                ("candidate_id", wanted), ("target_id", target_label(key)),
                ("why", f"This row is another transcript or allele of {target_label(key)}, which is "
                        f"already in the comparison. The tumour measurements behind it are the same "
                        f"measurements, so it is shown within that target rather than beside it.")]))
            continue
        if len(targets) >= slots:
            merged.append(OrderedDict([
                ("candidate_id", wanted), ("target_id", target_label(key)),
                ("why", f"A comparison holds {slots} distinct targets. This one is beyond that.")]))
            continue
        seen.add(key)
        rows = by_target[key]
        chosen = [r for r in rows if r["candidate_id"] == wanted]
        target = OrderedDict([
            ("target_id", target_label(key)),
            ("asked_for", wanted),
            ("candidate_ids", [r["candidate_id"] for r in rows]),
            ("rows_in_report", [r["row"] for r in rows]),
            ("variant", OrderedDict([
                ("chromosome", row["chromosome"]), ("position", row["position"]),
                ("reference", row["reference"]), ("alternate", row["alternate"]),
                ("build", manifest.get("build")),
                ("gene", row["gene"]), ("gene_id", row["gene_id"]),
                ("source", (row.get("sources") or {}).get("variant")),
            ])),
            ("patient", manifest.get("patient")),
            ("specimen", manifest.get("specimen")),
            ("time_point", manifest.get("time_point")),
            ("dna", _dna(rows, manifest)),
            ("rna", _rna(rows)),
            ("predicted", _predicted(chosen or rows, manifest)),
            ("all_rows_for_this_target", _predicted(rows, manifest)["rows"]),
            ("conflicts", [c for r in rows for c in (r.get("conflicts") or [])]),
        ])
        target["ordering"] = _ordering(rows, every_row, manifest)
        target["missing"] = _missing(target)
        target["not_in_this_profile"] = [
            OrderedDict([("key", k), ("assay", title), ("why", why)])
            for k, title, why in ASSAYS_NOT_IN_PROFILE]
        targets.append(target)

    empty = max(0, slots - len(targets))
    why_empty = None
    if empty:
        distinct = len(by_target)
        if distinct <= len(targets):
            why_empty = (f"This case holds {distinct} distinct target{'' if distinct == 1 else 's'}, "
                         f"so {empty} slot{' is' if empty == 1 else 's are'} empty because there is "
                         f"nothing else to put there. What was read is shown.")
        elif not candidate_ids:
            why_empty = (f"No targets were chosen yet. Add up to {slots} from the table to compare "
                         f"them.")
        else:
            why_empty = (f"{empty} slot{' is' if empty == 1 else 's are'} empty because the shortlist "
                         f"names fewer than {slots} distinct targets. Rows of a target already shown "
                         f"are listed below it, not beside it.")
    return OrderedDict([
        ("review", REVIEW),
        ("profile", ledger.get("profile")),
        ("rules", ledger.get("rules")),
        ("slots", slots),
        ("asked", list(candidate_ids)),
        ("targets", targets),
        ("merged", merged),
        ("not_found", not_found),
        ("slots_empty", empty),
        ("why_empty", why_empty),
        ("distinct_targets_in_case", len(by_target)),
        ("candidate_rows_in_case", len(every_row)),
        ("note", "Every value here is read from the record stored with this revision. Nothing is "
                 "recalculated, nothing is combined across measurements, and no number here says "
                 "whether a target would raise a response."),
    ])


def swap(ledger, shortlist, out_id, in_id, slots=SLOTS):
    """What changes if one target is swapped for another: by specimen, by assay, both ways.

    Returns the two comparisons and the differences between them, stated as what is gained and what
    is lost rather than as a better-or-worse verdict, because these files carry no outcome to call
    one better. A swap changes the draft and nothing else; the order the case shipped with stays
    available beside it.
    """
    shortlist = list(shortlist)
    if out_id not in shortlist:
        raise processed.ProfileError(f"{out_id} is not in this shortlist, so it cannot be swapped out.")
    after = [in_id if cid == out_id else cid for cid in shortlist]
    before_view, after_view = compare(ledger, shortlist, slots), compare(ledger, after, slots)
    by_id = {row["candidate_id"]: row for row in ledger["candidates"]}
    leaving, arriving = by_id.get(out_id), by_id.get(in_id)
    if arriving is None:
        raise processed.ProfileError(f"{in_id} is not in the record stored with this revision.")

    def evidence(row):
        rows = [r for r in ledger["candidates"] if target_key(r) == target_key(row)]
        rna = _rna(rows)
        return {
            "gene-level tumour RNA": rna["gene_level"]["reported"],
            "variant-specific RNA": rna["variant_specific"]["reported"],
            "a predicted affinity": _num(row.get("predicted_affinity")) is not None,
            "a predicted percentile": _num(row.get("predicted_percentile")) is not None,
            "tumour DNA read counts": rows[0].get("tumor_dna_alt_reads") is not None,
        }

    had, has = evidence(leaving) if leaving else {}, evidence(arriving)
    gained = sorted(k for k in has if has[k] and not had.get(k))
    lost = sorted(k for k in had if had[k] and not has.get(k))
    same = sorted(k for k in has if has[k] and had.get(k))
    same_specimen = True
    return OrderedDict([
        ("review", REVIEW),
        ("out", OrderedDict([("candidate_id", out_id),
                             ("target_id", target_label(target_key(leaving)) if leaving else None)])),
        ("in", OrderedDict([("candidate_id", in_id),
                            ("target_id", target_label(target_key(arriving)))])),
        # One case is one specimen of one patient, confirmed at import, so a swap inside it never
        # crosses specimens. The comparison says so rather than leaving it to be assumed.
        ("specimen", OrderedDict([
            ("patient", ledger["manifest"].get("patient")),
            ("specimen", ledger["manifest"].get("specimen")),
            ("time_point", ledger["manifest"].get("time_point")),
            ("same_specimen", same_specimen),
            ("text", "Both targets are from the same specimen of the same patient at the same time "
                     "point, because one case holds one specimen."),
        ])),
        ("evidence_gained", gained),
        ("evidence_lost", lost),
        ("evidence_unchanged", same),
        ("before", before_view),
        ("after", after_view),
        ("note", "Gained and lost describe which measurements exist for each target, not which "
                 "target is more likely to raise a response. These files carry no such outcome."),
    ])
