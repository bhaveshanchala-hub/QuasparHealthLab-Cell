"""The two ways into a candidate review, and the handoff to a laboratory's own generator.

A researcher reaches Helios with one of two sets of processed files, and Helios says which one it is
reading rather than letting them find out from what appears:

  * **A candidate report** — the paired somatic VCF, the tumour RNA table and a candidate
    predictions report. The report is reconciled against the other records and the case opens as a
    candidate review.
  * **Variants and RNA only** — the paired somatic VCF and the tumour RNA table, with no report yet.
    There are no candidates, and none are invented. What was read is still worth reading, so the
    review of the variants and the tumour RNA stays, and the exact export that would turn it into a
    candidate review is named.

The second path used to end there: the review was shown once and then nothing held it, so a
researcher who came back with the report answered every manifest question again. This module keeps
that reviewed context — the confirmed answers, the fingerprints of the files they were confirmed
against, and what is missing — so the report can be added to the same context later. Adding it is
not a short cut past checking: the same files have to be the same bytes, the identifiers, the
reference build and the allele list are read again by the same profile, and a report that disagrees
with any of them is refused with the reason.

Helios does not generate candidates. ``generation_status`` says so in one place, lists the
requirements that would each have to be verified first, and is what the workspace shows instead of a
button that pretends to run something. What this module does build is the part that does not need
any of that: a coded job manifest a laboratory's own, already approved, offline generator can be
pointed at, a preflight that says whether a returned report belongs to this context, and the import
of its versioned output through the intake profile that already exists.

Nothing here runs a tool, opens a socket or reads a sequence.
"""

from collections import OrderedDict
import hashlib

import processed_intake as processed

HANDOFF = "helios-candidate-handoff/1"
JOB = "helios-candidate-job/1"

# The two entry paths, named. `needs` is in the profile's own role vocabulary.
ENTRY_PATHS = (
    OrderedDict([
        ("path", "candidate_report"),
        ("title", "I have a candidate report"),
        ("detail", "A pVACseq all_epitopes.tsv for this specimen, with the paired somatic VCF and the "
                   "tumour RNA table it was run against."),
        ("needs", (processed.VCF, processed.RNA, processed.EPITOPES)),
        ("opens", "A candidate review: the report reconciled against the other records, with every "
                  "value traceable to its file, row, column and unit."),
    ]),
    OrderedDict([
        ("path", "variants_and_rna"),
        ("title", "I do not have a candidate report yet"),
        ("detail", "The paired somatic VCF and the tumour RNA table on their own."),
        ("needs", (processed.VCF, processed.RNA)),
        ("opens", "A review of the variants and the tumour RNA, with no candidates. Helios holds the "
                  "reviewed answers so the report can be added later without setting the case up again."),
    ]),
)

# Each of these would have to be verified for this installation before Helios could offer to run a
# generator itself. None of them can be verified from inside the browser or from a file a researcher
# dropped, which is why generation is unavailable rather than merely unimplemented. The text of the
# requirements follows docs/processed-pipeline-next.md, "Stage one: a curated-input runner".
GENERATION_REQUIREMENTS = (
    OrderedDict([("requirement", "An approved tool"),
                 ("needs", "A named installation of a candidate-report generator that this laboratory "
                           "has approved, at a path on this machine, with the person or committee who "
                           "approved it recorded."),
                 ("verified", False),
                 ("why_not", "Helios has no way to see what is installed on this machine, and will not "
                             "accept a path from a dropped file as an approval.")]),
    OrderedDict([("requirement", "Required annotations and references"),
                 ("needs", "The reference genome for the confirmed build with its checksum, and the "
                           "annotation release the generator reads."),
                 ("verified", False),
                 ("why_not", "Neither is present here, and a build label in a file is not a reference.")]),
    OrderedDict([("requirement", "Pinned versions"),
                 ("needs", "Tool version, predictor and predictor version, and the allele set the run "
                           "was given, all declared before the run and carried with its output."),
                 ("verified", False),
                 ("why_not", "A run record can be declared for an output that already exists, which is "
                             "what the result import reads. Declaring versions for a run Helios would "
                             "start requires the run.")]),
    OrderedDict([("requirement", "Authorization"),
                 ("needs", "The researcher's own authorization to run this tool on these records, on "
                           "this hardware."),
                 ("verified", False),
                 ("why_not", "Authorization is a decision at the institution, not a setting in this "
                             "repository, and no screen here may stand in for it.")]),
    OrderedDict([("requirement", "Verified offline execution"),
                 ("needs", "Evidence that the run touches no network Helios chose: the generator runs "
                           "on the researcher's own or institution-managed compute, and nothing leaves it."),
                 ("verified", False),
                 ("why_not", "The browser workspace is held to connect-src 'none' precisely so that it "
                             "cannot reach a predictor, and it must not gain a way to.")]),
)

# What a run record has to declare before Helios will record it beside a report. These are
# declarations about a run that already happened, read from the researcher, never measured here.
RUN_FIELDS = OrderedDict([
    ("tool", "The generator that produced this report, by name."),
    ("tool_version", "Its version, as the run record gives it."),
    ("reference_build", "The reference build the run used. It has to be the build this case confirmed."),
    ("reference_sha256", "The checksum of the reference the run read."),
    ("annotation_release", "The annotation release the run read."),
    ("predictor", "The binding predictor the run called."),
    ("predictor_version", "Its version."),
    ("alleles", "The allele set the run was given."),
    ("ran_offline", "Whether the run was executed without network access, as a plain yes."),
    ("approved_by", "Who at the institution approved running this tool on these records."),
])

NOT_RUN_HERE = ("Helios did not run this tool, did not choose its parameters and does not re-rank its "
                "output. This record is what you declared about a run you did.")


def generation_status():
    """Whether Helios can generate a candidate report. It cannot, and this says exactly why."""
    return OrderedDict([
        ("handoff", HANDOFF),
        ("available", False),
        ("reason", "Helios does not generate candidate reports. It reads one your laboratory produced. "
                   "Generating one here would mean running an approved tool against pinned references "
                   "and annotations, under your institution's authorization, with the run verified to "
                   "be offline. None of that can be established from this workspace."),
        ("requirements", [OrderedDict(r) for r in GENERATION_REQUIREMENTS]),
        ("what_works_instead", ["Export a coded job manifest for the generator your laboratory already "
                                "approves, and run it yourself, offline, on your own compute.",
                                "Check a returned report against this reviewed context before opening it.",
                                "Add the report to the same reviewed context, without setting the case "
                                "up again."]),
    ])


def context_key(patient, specimen):
    """A stable key for one specimen's reviewed context. The codes are hashed, never carried."""
    stamp = hashlib.sha256(f"{patient}\x1f{specimen}".encode("utf-8")).hexdigest()
    return "await-" + stamp[:16]


def context_record(result, roles, created):
    """The reviewed context a variants-and-RNA review leaves behind, so a report can join it later.

    It holds the confirmed answers and the fingerprints of the files they were confirmed against. It
    holds no file contents: the files stay where the researcher keeps them, and the fingerprints are
    what proves the ones offered later are the same ones.
    """
    reviewed = result["manifest"]
    report = result["inputs"][processed.EPITOPES]
    held = [r for r in (processed.VCF, processed.RNA) if r in result["file_sha256"]]
    return OrderedDict([
        ("handoff", HANDOFF),
        ("profile", result["profile"]),
        ("rules", result["rules"]),
        ("key", context_key(reviewed["patient"], reviewed["specimen"])),
        ("created", created),
        ("review_kind", result["review_kind"]),
        ("patient", reviewed["patient"]),
        ("specimen", reviewed["specimen"]),
        ("title", reviewed["diagnosis"] or reviewed["patient"]),
        ("data_origin", reviewed["data_origin"]),
        ("manifest", reviewed),
        ("file_sha256", OrderedDict((r, result["file_sha256"][r]) for r in held)),
        ("file_names", OrderedDict((r, n) for r, n in sorted(roles.items()) if r in held)),
        ("counts", result["counts"]),
        ("missing_role", processed.EPITOPES),
        ("missing_title", processed.ROLE_TITLES[processed.EPITOPES]),
        ("needed_export", report.get("needed_export") or
         "a pVACseq all_epitopes.tsv whose rows this profile can read"),
        ("note", "Nothing was stored as a case: a case is a reviewed candidate shortlist and there is "
                 "nothing here to shortlist yet. What is held is your confirmed answers and the "
                 "fingerprints of the two files they were confirmed against."),
    ])


def job_manifest(context, stamp):
    """The coded job a laboratory's own generator can be pointed at.

    Everything in it is already in the reviewed context: the codes, the build, the alleles, the units
    and the fingerprints of the inputs. It names no path on this machine, carries no file contents,
    and asks for nothing back except the generator's own output and a declaration of how it ran.
    """
    reviewed = context["manifest"]
    body = OrderedDict([
        ("format", JOB),
        ("prepared", stamp),
        ("context", context["key"]),
        ("patient", reviewed["patient"]),
        ("specimen", reviewed["specimen"]),
        ("reference_build", reviewed["build"]),
        ("alleles", list(reviewed["hla"])),
        ("binding_units_expected", reviewed["binding_units"]),
        ("predictor_confirmed", reviewed["predictor"]),
        ("predictor_version_confirmed", reviewed["predictor_version"]),
        ("inputs", [OrderedDict([("role", role), ("title", processed.ROLE_TITLES[role]),
                                 ("file", context["file_names"].get(role)),
                                 ("sha256", digest)])
                    for role, digest in context["file_sha256"].items()]),
        ("wanted", OrderedDict([
            ("role", processed.EPITOPES),
            ("title", processed.ROLE_TITLES[processed.EPITOPES]),
            ("description", context["needed_export"]),
            ("columns_required", list(processed.REQUIRED_COLUMNS)),
        ])),
        ("declare_with_the_output", [OrderedDict([("field", f), ("meaning", m)])
                                     for f, m in RUN_FIELDS.items()]),
        ("constraints", [
            "Run the generator yourself, on your own or institution-managed compute. Helios starts "
            "nothing and reaches nothing.",
            "Use the alleles and the reference build above. Helios does not add an allele to a case "
            "from a report, and will refuse a report whose coordinates are on another build.",
            "Return the generator's output unchanged. Helios reads it with the same profile, the same "
            "refusals and the same evidence record as a hand-dropped export.",
            "Keep the two input files as they are. A report is only accepted against the same bytes "
            "these fingerprints were taken from.",
        ]),
        ("helios_did_not", [NOT_RUN_HERE,
                            "No part of this job was sent anywhere. This file was written in your "
                            "browser, on this device."]),
    ])
    return body


def read_run(payload):
    """One declared run record, or a refusal naming what is undeclared.

    Every field is required: a run record with holes in it is worse than none, because it reads as
    provenance. `ran_offline` has to be an explicit yes; Helios cannot check it and will not assume it.
    """
    if payload is None:
        return None
    if not isinstance(payload, dict):
        raise processed.ProfileError("The run record must be a single object.")
    unknown = sorted(set(payload) - set(RUN_FIELDS))
    if unknown:
        raise processed.ProfileError("The run record holds fields this profile does not read: "
                                     + ", ".join(unknown[:6]) + ".")
    out = OrderedDict()
    missing = []
    for field in RUN_FIELDS:
        value = payload.get(field)
        if field == "alleles":
            if (not isinstance(value, list) or not value
                    or not all(isinstance(a, str) and processed.HLA_CLASS_I.fullmatch(a.strip())
                               for a in value)):
                missing.append(field)
                continue
            out[field] = sorted({a.strip() for a in value})
            continue
        if field == "ran_offline":
            if value is not True and str(value).strip().lower() not in ("yes", "true"):
                missing.append(field)
                continue
            out[field] = True
            continue
        if not isinstance(value, str) or not value.strip() or len(value.strip()) > 200:
            missing.append(field)
            continue
        out[field] = value.strip()
    if missing:
        raise processed.ProfileError(
            "This run record does not declare " + ", ".join(f.replace("_", " ") for f in missing[:6])
            + ". A report is read without a run record, and then says no run was declared; a partial "
              "run record is not recorded, because an incomplete declaration reads as provenance.")
    if out["reference_sha256"].lower() != out["reference_sha256"]:
        out["reference_sha256"] = out["reference_sha256"].lower()
    out["recorded_by_helios"] = NOT_RUN_HERE
    return out


def _state(ok, text):
    return OrderedDict([("ok", bool(ok)), ("text", text)])


def preflight(context, offered, run=None):
    """Whether a returned report belongs to this reviewed context, before anything is opened.

    `offered` is a list of (name, bytes) — the files the researcher has now. Nothing is stored and no
    case is opened: this answers, in order, whether the two reviewed inputs are the same bytes, a
    report is present and readable, and the alleles and build it names agree with the confirmed ones.
    """
    by_name = OrderedDict((name, data) for name, data in offered)
    digests = OrderedDict((name, processed.digest(bytes(data))) for name, data in by_name.items())
    checks, roles = [], OrderedDict()
    held = context["file_sha256"]
    for role, want in held.items():
        title = processed.ROLE_TITLES[role]
        match = next((n for n, d in digests.items() if d == want), None)
        if match:
            roles[role] = match
            checks.append(_state(True, f"{title}: {match} is the file this context was reviewed from."))
            continue
        named = context["file_names"].get(role)
        if named and named in digests:
            checks.append(_state(False, f"{title}: {named} is not the same file any more. It was "
                                        f"reviewed under another set of bytes, so a report cannot be "
                                        f"added against it. Review the files again."))
        else:
            checks.append(_state(False, f"{title}: not among the files you chose. Add "
                                        f"{named or 'it'} back, unchanged."))
    proposed = processed.recognize(list(by_name.items()))
    report_name = next((g["name"] for g in proposed if g["role"] == processed.EPITOPES), None)
    declared = OrderedDict()
    if report_name is None:
        checks.append(_state(False, f"{processed.ROLE_TITLES[processed.EPITOPES]}: not among the files "
                                    f"you chose. This context is waiting for {context['needed_export']}."))
    else:
        roles[processed.EPITOPES] = report_name
        declared = processed._declares(processed.EPITOPES, by_name[report_name])
        if not declared.get("columns_read"):
            checks.append(_state(False, f"{report_name} has no column this profile reads. It is not a "
                                        f"candidate report this profile can read."))
        else:
            checks.append(_state(True, f"{processed.ROLE_TITLES[processed.EPITOPES]}: {report_name}."))
        confirmed = list(context["manifest"]["hla"])
        found = declared.get("hla") or []
        extra = [a for a in found if a not in confirmed]
        if extra:
            checks.append(_state(False, "The report names alleles this case did not confirm ("
                                        + ", ".join(extra[:4]) + "). The confirmed alleles are "
                                        + ", ".join(confirmed) + ". Helios does not add an allele to a "
                                          "case from a report."))
        elif found:
            checks.append(_state(True, "Every allele in the report is one this case confirmed."))
        else:
            checks.append(_state(False, "No readable class I allele was found in the report, so its "
                                        "alleles cannot be checked against the confirmed ones."))
    # Everything checked so far is about the files themselves, and a problem with one of them can only
    # be fixed by choosing the files again. What follows is about the declared run, which is answered in
    # the same place it is asked, so the two are reported apart: a wrong declaration must not look like
    # a wrong file, and must not take the way forward away.
    files_ready = all(c["ok"] for c in checks) and processed.EPITOPES in roles
    record = None
    run_problem = None
    if run is not None:
        try:
            record = read_run(run)
        except processed.ProfileError as problem:
            run_problem = str(problem)
            checks.append(_state(False, run_problem))
        if record:
            build = context["manifest"]["build"]
            if record["reference_build"] != build:
                same = frozenset((record["reference_build"], build)) in processed.SAME_ASSEMBLY
                checks.append(_state(False, f"The run declares reference build "
                                            f"{record['reference_build']} and this case confirmed {build}."
                                            + (" They name the same assembly under different conventions;"
                                               " Helios reports the pairing and never rewrites a build"
                                               " label, so confirm which one these coordinates are on."
                                               if same else " Coordinates from two builds are not"
                                               " comparable.")))
            else:
                checks.append(_state(True, f"The run declares reference build {build}, the one this case "
                                           f"confirmed."))
            unconfirmed = [a for a in record["alleles"] if a not in context["manifest"]["hla"]]
            if unconfirmed:
                checks.append(_state(False, "The run was given alleles this case did not confirm ("
                                            + ", ".join(unconfirmed[:4]) + ")."))
            else:
                checks.append(_state(True, "The run was given alleles this case confirmed."))
    return OrderedDict([
        ("handoff", HANDOFF),
        ("context", context["key"]),
        ("ready", files_ready and all(c["ok"] for c in checks)),
        ("files_ready", files_ready),
        ("checks", checks),
        ("roles", roles),
        ("report_declares", declared),
        ("run", record),
        ("run_problem", run_problem),
        ("generation", generation_status()),
        ("note", "Nothing was opened and nothing was stored by this check.",),
    ])
