# The next stage: a lab-approved pipeline beside Studio

Studio reads **processed** results. It does not align reads, call variants, quantify expression or
predict epitopes, and it will not start doing any of those because a file was dropped on it. This
document is the proposal for the stage after the one that now exists: connecting a workflow the
laboratory already approves, running on hardware the laboratory already controls, so that a
researcher who has FASTQ or BAM/CRAM can reach the same reviewed shortlist without Studio pretending
to have done the computation.

Nothing here is built. It is a proposal with a gate in front of it.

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
