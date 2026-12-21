# Helios — remaining limitations

Everything a researcher or reviewer should know before trusting this software. Current as of the
scientific-usefulness milestone.

## Scientific

1. **No method in Helios has beaten its baseline on an independent test.** The pre-registered Zhao
   evaluation gave the learned model coverage@3 0.275 against binding-only 0.250 — +2.5 points, CI
   \[−2.5, +7.5\], below the +5-point bar. The pre-registered TESLA challenger lost outright (0.5 vs
   0.667). Retrieval as a ranking feature changed 0 of 6 shortlists. Binding alone is the default
   because nothing has earned the right to replace it.
2. **Both methods are at chance in the Zhao cohort.** 53 of 80 held-out patients had no responsive
   target, and uniform-random selection scores 0.2479 against the learned model's 0.275.
3. **No calibration has been evaluated for any learned component.** Scores are ordinal ranks only.
   Helios shows no probability anywhere, and must not until calibration is measured.
4. **Binding values are predictions supplied by the researcher's own pipeline**, not laboratory
   measurements. Helios does not predict binding and does not check the predictor.
5. **The evidence library Studio searches has never been scored.** The 95.2% hit@1 figure comes from
   library 1's 63-question held-out set, a smaller and different corpus. Library 2 (1,582 claims) has
   no benchmark, no fitted model, and only 135 of 486 development answer keys — all automated, where
   the key policy requires human keys.
6. **No human has verified a single library claim against its source paper.** Every accuracy figure is
   the repository's own automated re-read.
7. **Retrieval covers part of the field.** Absence of a matching passage is not evidence that no such
   study exists, and Studio says so whenever it declines.
8. **Library 2 records no passage location finer than "abstract."** A researcher cannot jump to a
   figure or page from Helios.
9. **27 of 1,582 claims have no DOI or PMID.** All are database releases (for example Reactome release
   98), labelled as such rather than presented as papers.
10. **Nothing here estimates vaccine effect, immune response or tumour outcome**, and the draft
    comparison measures evidence coverage only. Editing a draft changes what is known about a set of
    targets; it simulates nothing.

## Product

11. **No researcher has used this build.** Time to review a case, accuracy a researcher achieves, task
    completion and improvement over a manual workflow are all unmeasured. The protocols sit unrun in
    `experiments/evidence-review-pilot-1/`, `pilot/`, and — for Studio itself —
    `experiments/studio-pilot-1/` with its materials in `docs/pilot/studio/`. That last one is
    written, tested and registered to nobody; its `result.json` says `run: false, participants: 0`,
    and the scorer refuses to run until a human registers the plan. Whether Studio's wording is
    read as intended is therefore still a hypothesis, not a finding.
12. **The literature feature needs the claim library.** It is now shipped in the Studio ZIP (5.3 MB).
    The optional sentence encoder (~90 MB) is not shipped and not needed; Studio is lexical-only by
    design.
13. **The index takes about 11 seconds to build once per server start**, in a background thread. A
    question asked within the first few seconds of starting the app waits for it.
14. **Studio covers one workflow.** Zhao evaluation, TG4050, ranking freeze, outcome entry and locking
    remain in Advanced tools; the claim-library interpretation, expert review and drug-response tools
    remain on the workspace page or the CLI.
15. **Blinded cases withhold post-vaccination evidence by design**, so a blinded case shows less than
    the data contains. This is deliberate and is stated on screen.
16. **The processed-results path reads one bounded input profile, and the biggest limitation is that
    profile's width.** It takes a paired somatic VCF, a one-gene-per-row tumour RNA table and a
    documented `all_epitopes.tsv`, and within those it reads single-base, single-alternate,
    class I rows only. Everything else — multi-allelic rows, insertions and deletions,
    frameshifts, class II, transcript-level expression, a second genome build — is refused by the
    row with a reason, never converted. A laboratory whose exports fall outside that profile cannot
    use this path at all, and on the public pVACtools v7.1.7 export 154 of 842 rows are refused for
    exactly these reasons. Widening the profile is the next piece of work, not a setting. A drop
    without the predictor report is read as a variants-and-RNA review, which is useful but is not a
    candidate review: a case still requires a report this profile can read.
17. **The unit of the IC50 columns comes from the researcher, because the tool's documentation does
    not state it.** Helios carries the declared unit with every value and converts nothing; a
    percentile is never read as a concentration. If the declaration is wrong, the number is wrong,
    and Helios cannot tell.

## Data and artifacts

18. **No genuine learned weight is committed, ever.** Every one derives from licensed patient-level
    data. A clean clone has the code, plans, locks and reveals — not the weights. `real_model_diagnosis()`
    reports `absent` there, and Studio says so.
19. **The TESLA freeze cannot be re-verified in this container.** A now-fixed defect let the synthetic
    demo and the test suite overwrite the local frozen artifacts; the licensed workbook is not present
    here to refit them. The committed lock and reveals preserve the result. See
    `docs/model-weight-verification.md` §2.
20. **`qhl-vaccine-benchmark-model/2` — the artifact the product compares against — has no committed
    freeze of its own.** Its weights appear only in `reveal-rag.json.product_model` and the git-ignored
    cache.
21. **`examples/vaccine-cases/four-candidate-check/authentic/` contains invented data** despite its
    folder name, as its own README states.

## Scope

22. Helios does not design vaccine sequences, select patients, recommend treatment, or make any
    clinical claim. It is research software for ordering and reading evidence about candidate targets,
    run locally, on coded data.
