# The next stage: a lab-approved pipeline beside Studio

Studio reads **processed** results. It does not align reads, call variants, quantify expression or
predict epitopes, and it will not start doing any of those because a file was dropped on it. This
document is the proposal for the stage after the one that now exists: connecting a workflow the
laboratory already approves, running on hardware the laboratory already controls, so that a
researcher who has FASTQ or BAM/CRAM can reach the same reviewed shortlist without Studio pretending
to have done the computation.

The half of stage one that needs no generator is now built, and is described under
[What is shipped now](#what-is-shipped-now-the-handoff-without-the-run). Everything that would have
Helios *start* a run is still a proposal with a gate in front of it.

## Five separate capabilities

They are listed separately because conflating them is the mistake this project keeps refusing to
make. Each has its own evidence, its own failure modes and its own reviewers.

| Capability | What it does | Where it is today |
|---|---|---|
| 1. Load a file | read a processed export and say what is in it | **shipped** — `docs/processed-intake.md` |
| 2. Process reads | alignment, deduplication, coverage | not in Helios; the laboratory's pipeline |
| 3. Identify variants | somatic calling, filtering, annotation | not in Helios; the laboratory's pipeline |
| 4. Generate candidate hypotheses | epitope prediction and ranking | **upstream**, read as reported |
| 5. Validate immune responses | wet-lab assays, patient outcomes | outside software entirely |

Helios does (1), reads the output of (3) and (4) as reported, and records what it could not join.
A report Helios reads is not a discovery Helios made, and no screen in the product says otherwise.

## Stage one: a curated-input runner, no raw sequence

The first useful step needs no read processing at all.

**What the researcher has.** Annotated somatic results, a tumour RNA quantification and a confirmed
HLA type, all from their own lab, plus a local candidate-report generator they already run — a
pinned pVACseq installation, or the equivalent their institution has approved.

**What Helios adds.** A runner that:

- records the **exact versions** of every tool and reference in the run — tool version, reference
  genome build and its checksum, annotation release, predictor and allele set — and refuses to run
  when any of them is undeclared;
- runs the generator **on the researcher's own machine or their institution-managed compute**,
  never on a Helios server and never over a network Helios chose;
- writes the generator's outputs to disk unchanged, and then hands them to the intake profile that
  already exists, so the reconciliation, the refusals and the evidence record are the same ones a
  hand-dropped export gets;
- carries the run record into the case ledger, so a reader can see which versions produced the
  candidates they are reading;
- never sends a sequence, an identifier, a file name or an outcome anywhere.

**What it does not do.** It does not choose the tool, tune its parameters, re-rank its output or
claim its results. If the generator fails, the case does not open and the researcher gets the
generator's own error, not an interpretation of it.

## What is shipped now: the handoff without the run

Stage one has two halves. One of them needs an approved generator on this machine; the other needs
nothing Helios cannot see, and it is the half a researcher without a candidate report actually hits.
That half is built, in `src/candidate_handoff.py`, and it is what the local workspace offers.

**The two entry paths are named, not discovered.** On the confirm step, Helios states which of them
these files are on and what the other one would need:

| Path | Files | What opens |
|---|---|---|
| A candidate report | paired somatic VCF + tumour RNA table + `all_epitopes.tsv` | a candidate review |
| No candidate report yet | paired somatic VCF + tumour RNA table | a review of the variants and the tumour RNA, with no candidates |

**The review is held, so the case is not set up twice.** A variants-and-RNA review leaves a
*reviewed context* in the tab: the manifest the researcher confirmed, the SHA-256 of the two files
it was confirmed against, the counts, and the export that is missing. It holds **no file contents**
and is not a case — there is nothing to shortlist yet. It is listed on the home screen, saved into
the project file and restored from it, and it is dropped the moment its case opens.

**The job manifest is coded and local.** "Export a job for your lab" writes a JSON file the
laboratory's own generator can be pointed at: the codes, the confirmed build, the confirmed alleles,
the expected binding units, the fields this profile reads, both input fingerprints, the ten fields
the run must declare, and a statement that Helios ran nothing. It names no path on this machine,
carries no file contents and is written in the browser.

**The returned report is checked before anything opens.** The preflight answers, in order: are the
two reviewed inputs the same bytes; is a readable report present; do its alleles agree with the
confirmed ones. A file that moved is named and refused — the review is untouched. The checks about
the *files* and the checks about the *declared run* are reported apart (`files_ready` against
`ready`), because a wrong declaration is corrected where it is asked and must not read as a file to
choose again.

**A run record is all or nothing.** The ten fields of `RUN_FIELDS` are each required, `ran_offline`
has to be an explicit yes, and a partial declaration is refused rather than stored, because an
incomplete declaration reads as provenance. A report with no run record at all opens, and the case
says no run was declared. A declared run is carried into the ledger beside the case, with the
sentence that Helios did not run the tool, did not choose its parameters and does not re-rank its
output.

**Generation itself is unavailable, and says why.** `generation_status()` is one place that answers
"can Helios generate the report?" with no, the reason, and the five requirements — an approved tool,
required annotations and references, pinned versions, authorization, verified offline execution —
each marked unverified with what cannot be established from a browser. None of them can be
established from a file a researcher dropped, which is why this is unavailable rather than merely
unimplemented. The browser workspace runs under `connect-src 'none'`: it cannot reach a predictor,
and must not gain a way to. Raw reads stay unsupported by name.

Tested by `tests/test_candidate_handoff.py` and, in a real browser, by
`tests/browser_candidate_handoff.cjs`.

## Stage two: paired FASTQ or BAM/CRAM — gated, not scheduled

Raw sequencing stays unsupported in Studio. It becomes a candidate for support only when **all** of
these exist, and each is a separate piece of evidence:

1. **An end-to-end comparison against an independent reference.** The same inputs through the
   proposed pipeline and through a reference pipeline run by someone else, with the variant-level
   and expression-level agreement reported, including the disagreements.
2. **Its own validation**, pre-registered before the comparison is run, with the pass mark written
   down first.
3. **A privacy review** of a path that now handles raw sequence: what is written to disk, what is
   kept, what is deleted, and what a project file would contain. The current defaults — no network,
   no persistent browser storage, no raw sequence in projects or exports — have to hold or be
   explicitly and visibly changed.
4. **Realistic resource tests**: the actual CPU, memory, disk and wall-clock for a real exome and a
   real transcriptome on the hardware a laboratory has, measured, not estimated.

Until those four exist, Studio refuses FASTQ, BAM and CRAM by name and says which processed export
it needs instead. That refusal is a feature and is tested.

## What would have to be decided first

- **Who approves the pipeline.** "Lab-approved" has to mean a named person or committee at the
  institution, not a default in this repository.
- **Where the compute lives.** A researcher's workstation and institution-managed compute are
  different privacy problems; a shared cluster has queues, shared scratch and an administrator.
- **How versions are pinned.** A container digest, an environment lock file, or both — and what
  happens to an old case when the pinned version changes.
- **What happens to intermediates.** Alignments are large and identifying. Whether they are kept,
  and for how long, is the laboratory's decision and has to be recorded with the case.

## What this stage would not change

The review surface, the refusals, the evidence record and the privacy defaults stay as they are. The
point of connecting a pipeline is to put more cases in front of a researcher's judgement, not to
move the judgement into the software.
