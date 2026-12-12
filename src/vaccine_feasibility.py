"""vaccine-feasibility-1: can TESLA be used as a retrospective ranking benchmark for neoantigen vaccines?

This module keeps the vaccine question distinct from the gene-expression study in helios_study.py.
helios_study.py asks which genes changed in tumor cells after an idiotype DNA vaccine. This module asks a
different, earlier question: given a patient's candidate neoantigens, can a method rank the few that are
actually recognized by that patient's own T cells near the top of the list?

The benchmark it audits is TESLA (the Tumor neoantigen SELection Alliance; Wells et al., Cell 2020). TESLA
pooled many prediction pipelines against a common set of candidate neoantigens with experimentally measured
immunogenicity (recognition by autologous T cells). The validation slice this audit targets has, by the
consortium's public reporting, 608 synthesized candidate peptides across 6 patients, of which 37 were
validated as immunogenic.

LICENSE AND ACCESS (why nothing from TESLA is committed to this repository):
  - Table S4 of the TESLA paper is an Elsevier / NIH-PMC supplementary file. Its text is under the
    publisher's license and is not redistributed here.
  - The underlying candidate-level data are archived on Synapse under accession syn21048999, which is
    controlled access and governed by a data-use agreement. Controlled data are not downloaded here and,
    if a user obtains them, must live under .data-cache/ (git-ignored), never in a commit.
  So this file ships a design, a planner, and a clearly-synthetic fixture. The planner runs on real data
  only if the user places a de-identified, aggregated per-patient table under .data-cache/ themselves.

What is committed: the audit (public facts and the registered design), the planner code, and the synthetic
demonstration. What is never committed: any TESLA candidate text, peptide sequence, HLA genotype, or
per-patient positive count taken from the licensed table.

Research-use only. Nothing here is a treatment recommendation.

    python src/vaccine_feasibility.py audit        # public facts, access status, registered design
    python src/vaccine_feasibility.py separate      # can inputs be separated from the outcome in what's obtainable?
    python src/vaccine_feasibility.py lock-panels    # register the panel rule + comparator before any reveal
    python src/vaccine_feasibility.py demo           # run the planner on the synthetic fixture (labelled synthetic)
    python src/vaccine_feasibility.py score PATH      # run the per-patient planner on a local table (not committed)
    python src/vaccine_feasibility.py panels PATH     # reconstruct ten-candidate panels from a local TESLA S4
"""
import argparse
import json
import hashlib
from collections import OrderedDict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments" / "vaccine-feasibility-1"
LOCAL = ROOT / ".data-cache" / "vaccine-feasibility-1"

# Public marginal counts (from the consortium's public reporting, not from the licensed table):
TESLA_PATIENTS = 6
TESLA_CANDIDATES = 608
TESLA_POSITIVES = 37
BUDGET = 3                       # a lab that can test only three candidates per patient
BOOT_DRAWS = 2000
SEED = 20241206

# Candidate-level fields the design expects (names only; no values are redistributed). A real table placed
# under .data-cache/ should expose, per candidate: patient id, a method score column per method, and a
# binary "recognized" truth label from the T-cell assay.
EXPECTED_FIELDS = ("patient", "candidate", "recognized")

# Reconstruction + locked comparator for the ten-to-three panel view (registered before any reveal).
PANEL_SIZE = 10
# The one established, pre-registered comparator: predicted MHC-I binding affinity (NetMHCpan, nM). Lower is
# a stronger binder, so the panel is ranked by ascending affinity and the strongest BUDGET are picked.
COMPARATOR_INPUT = "NETMHC_PAN_BINDING_AFFINITY"
BINDER_FLOOR_NM = 500.0          # a candidate with predicted affinity > 500 nM is not a confident binder
OUTCOME_COLUMN = "VALIDATED"      # binary T-cell recognition in TESLA Table S4
PATIENT_COLUMN = "PATIENT_ID"
CANDIDATE_COLUMN = "PMHC"
# Table S4 candidate-level schema (column headers only — a schema, not redistributed table content). The
# point of listing it is the separability finding: inputs and the outcome coexist at candidate level.
S4_INPUT_COLUMNS = ("NETMHC_PAN_BINDING_AFFINITY", "MEASURED_BINDING_AFFINITY", "TUMOR_ABUNDANCE",
                    "BINDING_STABILITY", "FRAC_HYDROPHOBIC", "AGRETOPICITY", "FOREIGNNESS",
                    "MUTATION_POSITION", "PEP_LEN", "NUMBER_PREDICTING")


def utc_now():
    import time
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, sort_keys=False) + "\n")


def read_json(path):
    return json.loads(Path(path).read_text())


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


# ----------------------------------------------------------------- the planner (works on any patient table)

def _recovered(scores, recognized, budget, rng):
    """How many recognized candidates fall in the top `budget` by `scores`, averaging over tie orderings.

    Ties at the budget boundary are resolved by expectation: if the boundary score band holds k recognized
    and m total slots remain, the recovered count is exact fractional, so no ranking method is flattered or
    penalised by an arbitrary tie-break. Returns (recovered, n_recognized)."""
    scores = np.asarray(scores, float)
    recognized = np.asarray(recognized, bool)
    n = len(scores)
    budget = min(budget, n)
    order = np.argsort(-scores, kind="stable")
    s_sorted = scores[order]
    rec_sorted = recognized[order]
    # Everything strictly above the boundary score is certainly selected.
    if budget == 0:
        return 0.0, int(recognized.sum())
    boundary = s_sorted[budget - 1]
    above = s_sorted > boundary
    certain = int(above.sum())
    band = s_sorted == boundary
    slots_left = budget - certain
    band_rec = int(rec_sorted[band].sum())
    band_n = int(band.sum())
    recovered = float(rec_sorted[above].sum())
    if band_n > 0 and slots_left > 0:
        recovered += band_rec * (slots_left / band_n)   # expected hits among tied candidates
    return recovered, int(recognized.sum())


def budget_of_three(patients, methods, budget=BUDGET, seed=SEED):
    """patients: list of dicts {patient, recognized: [bool], scores: {method: [float]}}.
    Returns per-patient and aggregate recovery at the given per-patient test budget, plus a random-pick
    reference computed in closed form (expected hits = budget * positives / candidates)."""
    rng = np.random.default_rng(seed)
    per_patient = []
    agg = {m: [] for m in methods}
    agg["random_pick"] = []
    agg["ceiling"] = []
    for p in patients:
        rec = np.asarray(p["recognized"], bool)
        n = len(rec)
        npos = int(rec.sum())
        row = OrderedDict([("patient", p["patient"]), ("candidates", n), ("recognized", npos)])
        b = min(budget, n)
        row["random_pick"] = round(b * npos / n, 4) if n else 0.0
        row["ceiling"] = float(min(b, npos))          # best possible at this budget
        agg["random_pick"].append(row["random_pick"])
        agg["ceiling"].append(row["ceiling"])
        for m in methods:
            recovered, _ = _recovered(p["scores"][m], rec, budget, rng)
            row[m] = round(recovered, 4)
            agg[m].append(recovered)
        per_patient.append(row)
    summary = OrderedDict()
    for m in list(methods) + ["random_pick", "ceiling"]:
        vals = np.asarray(agg[m], float)
        summary[m] = OrderedDict([
            ("total_recovered", round(float(vals.sum()), 4)),
            ("mean_per_patient", round(float(vals.mean()), 4)),
            ("patients", len(vals))])
    return OrderedDict([("per_patient", per_patient), ("summary", summary)])


def paired_advantage(patients, method, baseline, budget=BUDGET, draws=BOOT_DRAWS, seed=SEED):
    """Patient-clustered paired bootstrap of (method - baseline) recovery. The resampling unit is the whole
    patient, because a patient's candidates share HLA genotype and T-cell repertoire and must stay together.
    With only a handful of patients this interval is wide by construction; that width is the finding."""
    rng = np.random.default_rng(seed + 1)
    diffs = []
    for p in patients:
        rec = np.asarray(p["recognized"], bool)
        a, _ = _recovered(p["scores"][method], rec, budget, rng)
        b, _ = _recovered(p["scores"][baseline], rec, budget, rng)
        diffs.append(a - b)
    diffs = np.asarray(diffs, float)
    n = len(diffs)
    boots = np.array([diffs[rng.integers(0, n, n)].mean() for _ in range(draws)])
    return OrderedDict([
        ("method", method), ("baseline", baseline),
        ("observed_mean_diff_per_patient", round(float(diffs.mean()), 4)),
        ("per_patient_diffs", [round(float(x), 4) for x in diffs]),
        ("ci95", [round(float(np.percentile(boots, 2.5)), 4),
                  round(float(np.percentile(boots, 97.5)), 4)]),
        ("resampling_unit", "patient"), ("n_patients", n), ("draws", draws)])


# ----------------------------------------------------------------- feasibility verdict

def feasibility(n_patients=TESLA_PATIENTS, n_candidates=TESLA_CANDIDATES, n_positives=TESLA_POSITIVES,
                budget=BUDGET):
    """A plain assessment of statistical power, independent of any particular method."""
    base_rate = n_positives / n_candidates
    # Expected random-pick recovery across the cohort if the 37 positives were spread evenly:
    rand_total = budget * n_patients * base_rate
    notes = [
        "The resampling unit is the patient, so the paired method-minus-baseline comparison has "
        f"{n_patients} units. A 95% interval from {n_patients} clustered values is wide; a one- or "
        "two-patient swing moves it substantially.",
        f"The base recognition rate is {n_positives}/{n_candidates} = {base_rate:.3f}. At a budget of "
        f"{budget} per patient, blind random picking is expected to recover about "
        f"{rand_total:.1f} recognized candidates across the whole cohort if positives were spread evenly; "
        "they are not spread evenly, so per-patient ceilings differ and some patients cap the budget.",
        "Positives are concentrated in a subset of patients (public reporting), so cohort-level means are "
        "driven by those patients and a leave-one-patient-out view can swing hard.",
    ]
    verdict = ("Retrospectively illustrative, not powered to certify a ranker. TESLA can show, per patient, "
               "whether a method's top-3 would have recovered the recognized candidates, and that picture is "
               "worth showing. But with 6 patients the paired comparison cannot establish that one method "
               "beats a strong baseline with any useful confidence. Treat it as a case series, report every "
               "patient, and do not collapse it to a single win/lose number.")
    strengthen = [
        "More patients (the limiting axis), not more candidates per patient.",
        "A pre-registered single baseline (e.g. best predicted MHC-I binding rank) so the comparison is one "
        "paired contrast, not a search over baselines.",
        "Per-patient reporting with the recognized-candidate ceiling shown next to each method.",
        "An explicit abstention option: a patient with no candidate above a registered score floor is "
        "reported as 'no confident pick', not forced to spend the budget.",
    ]
    return OrderedDict([
        ("n_patients", n_patients), ("n_candidates", n_candidates), ("n_positives", n_positives),
        ("base_recognition_rate", round(base_rate, 4)),
        ("random_pick_expected_total_recovered_even_spread", round(rand_total, 3)),
        ("power_notes", notes), ("verdict", verdict), ("what_would_strengthen_it", strengthen)])


# ----------------------------------------------------------------- registered design + audit

def design_record():
    return OrderedDict([
        ("format", "qhl-vaccine-feasibility/1"),
        ("question", "Given a patient's candidate neoantigens, can a method rank the ones recognized by the "
                     "patient's own T cells into a small test budget?"),
        ("distinct_from", "helios-response-1 (gene-expression change after an idiotype DNA vaccine). That "
                          "study asks what changed after vaccination; this asks which candidates to test first."),
        ("benchmark", "TESLA (Tumor neoantigen SELection Alliance), Wells et al., Cell 2020."),
        ("public_marginals", OrderedDict([("patients", TESLA_PATIENTS), ("candidates", TESLA_CANDIDATES),
                                          ("validated_immunogenic", TESLA_POSITIVES)])),
        ("truth_label", "candidate recognized by autologous T cells in the consortium's assay (binary)."),
        ("split_discipline", "Keep each patient whole. A patient's candidates never straddle a train/test "
                             "split, because HLA genotype and TCR repertoire are patient-level confounders. "
                             "Evaluation is per patient (and leave-one-patient-out for any fitted ranker)."),
        ("budget", OrderedDict([("per_patient_tests", BUDGET),
                                ("metric", "recognized candidates recovered within the top-BUDGET by score"),
                                ("ties", "resolved by expectation at the budget boundary, so no method is "
                                         "flattered by an arbitrary tie-break"),
                                ("reference", "closed-form random-pick expectation and the per-patient "
                                              "recognized-candidate ceiling")])),
        ("comparison", "paired, patient-clustered bootstrap of method-minus-baseline recovery; report every "
                       "one of the 6 patients, not only the aggregate."),
        ("access_and_license", OrderedDict([
            ("table_s4", "Elsevier / NIH-PMC supplementary; not redistributed."),
            ("synapse", "syn21048999, controlled access under a data-use agreement; not downloaded here."),
            ("local_only", "any obtained data lives under .data-cache/ (git-ignored); never committed."),
            ("expected_fields", list(EXPECTED_FIELDS) + ["scores.<method> per candidate"])])),
        ("separability", separability()),
        ("panel_reconstruction_and_comparator", panels_lock()["spec"]),
        ("shadow_mode", shadow_mode_protocol()),
        ("gpu", gpu_proposal()),
    ])


def audit_record():
    design = design_record()
    feas = feasibility()
    out = OrderedDict([
        ("format", "qhl-vaccine-feasibility-audit/1"),
        ("made_utc", utc_now()),
        ("design", design),
        ("design_sha256", sha256_text(json.dumps(design, sort_keys=True))),
        ("feasibility", feas),
        ("committed_data", "none; this is a design + planner + synthetic demonstration only"),
    ])
    return out


# ----------------------------------------------------------------- synthetic fixture (clearly synthetic)

def synthetic_fixture(seed=SEED):
    """A fixture whose ONLY real quantities are the public marginals (6 patients, 608 candidates, 37
    positive). The per-patient split of positives, the scores, and the method behaviour are invented to
    exercise the planner. This is not TESLA data and must not be read as TESLA data."""
    rng = np.random.default_rng(seed)
    # Spread 608 candidates over 6 patients and 37 positives unevenly (a synthetic, not reported, pattern).
    n_per = np.array([128, 121, 110, 98, 84, 67])            # sums to 608
    assert n_per.sum() == TESLA_CANDIDATES
    pos_per = np.array([12, 9, 7, 5, 3, 1])                  # sums to 37
    assert pos_per.sum() == TESLA_POSITIVES
    patients = []
    for i in range(TESLA_PATIENTS):
        n, k = int(n_per[i]), int(pos_per[i])
        rec = np.zeros(n, bool)
        rec[rng.choice(n, k, replace=False)] = True
        # "binding" baseline: weak signal; "composite" method: stronger signal; "shuffled": no signal.
        noise = rng.normal(0, 1, n)
        binding = 0.6 * rec + noise
        composite = 1.3 * rec + 0.7 * noise + rng.normal(0, 0.5, n)
        shuffled = rng.normal(0, 1, n)
        patients.append(OrderedDict([
            ("patient", f"SYNTH-{i+1:02d}"),
            ("recognized", rec.tolist()),
            ("scores", OrderedDict([("composite", composite.tolist()),
                                    ("binding_baseline", binding.tolist()),
                                    ("shuffled_control", shuffled.tolist())]))]))
    return patients


def _methods_of(patients):
    return list(patients[0]["scores"].keys())


def _run(patients, label):
    methods = _methods_of(patients)
    table = budget_of_three(patients, methods)
    paired = paired_advantage(patients, methods[0], methods[1]) if len(methods) >= 2 else None
    return OrderedDict([
        ("format", "qhl-vaccine-feasibility-result/1"),
        ("made_utc", utc_now()),
        ("data", label),
        ("budget", BUDGET),
        ("per_patient", table["per_patient"]),
        ("summary", table["summary"]),
        ("paired_top_method_vs_baseline", paired),
        ("feasibility", feasibility()),
    ])


# ----------------------------------------------------------------- separability finding (what's obtainable)

def separability():
    """Can the method's inputs be separated from the outcome using only the obtainable table? TESLA Table S4
    ('master-bindings-selected') carries, per candidate, predictor columns AND the binary recognition outcome
    (VALIDATED), keyed by patient and PMHC. So a retrospective ranking check needs no controlled join: the
    established comparator's input (predicted MHC-I binding) and the truth label both live in the same public
    supplementary. The controlled Synapse record is required only to go BEYOND this — raw reads, full HLA
    typing, or new candidates — i.e. for a prospective deployment, not for this retrospective benchmark."""
    return OrderedDict([
        ("obtainable_table", "TESLA Table S4 (licensed supplementary; used locally, never committed)"),
        ("inputs_present", list(S4_INPUT_COLUMNS)),
        ("outcome_present", OUTCOME_COLUMN),
        ("key", [PATIENT_COLUMN, CANDIDATE_COLUMN]),
        ("inputs_separable_from_outcome", True),
        ("retrospective_benchmark_feasible", True),
        ("missing_partner_inputs_for_retrospective", []),
        ("missing_partner_inputs_for_prospective", [
            "per-patient 4-digit HLA genotype for a new patient (S4 covers only the 6 TESLA patients)",
            "a fresh autologous T-cell recognition assay to generate the truth label for new candidates",
            "raw candidate enumeration from tumor/normal sequencing (controlled Synapse syn21048999), to "
            "rank candidates the consortium did not synthesize",
        ]),
    ])


# ----------------------------------------------------------------- outcome-blind panel reconstruction + comparator

def reconstruct_panels(candidates, panel_size=PANEL_SIZE):
    """Group candidates by patient, order them by candidate id (a stable, label-blind, method-blind key),
    and cut them into consecutive non-overlapping panels of `panel_size`; drop any remainder shorter than a
    full panel. The rule never reads the recognition label, so it cannot stack positives — the panels are a
    reconstruction, labelled as such, not a TESLA-defined grouping."""
    by_patient = OrderedDict()
    for c in candidates:
        by_patient.setdefault(c["patient"], []).append(c)
    panels = []
    dropped_candidates = 0
    dropped_positives = 0
    for patient in sorted(by_patient):
        items = by_patient[patient]
        items = sorted(items, key=lambda c: str(c["candidate"]))
        full = (len(items) // panel_size) * panel_size
        for start in range(0, full, panel_size):
            members = items[start:start + panel_size]
            panels.append(OrderedDict([("patient", patient), ("panel_index", start // panel_size),
                                       ("reconstructed", True), ("members", members)]))
        for c in items[full:]:
            dropped_candidates += 1
            dropped_positives += 1 if c["recognized"] else 0
    return panels, OrderedDict([("dropped_candidates_in_partial_panels", dropped_candidates),
                                ("dropped_positives_in_partial_panels", dropped_positives)])


def comparator_pick(members, budget=BUDGET, floor_nm=BINDER_FLOOR_NM):
    """The locked comparator: rank a panel by ascending predicted MHC-I binding affinity and pick the
    strongest `budget` binders. A candidate above the binder floor is not a confident pick; if no candidate
    in the panel binds at or below the floor, the comparator abstains ('no confident pick') rather than
    spending the budget. Returns (picked_members, abstained)."""
    eligible = [m for m in members if m["binding_affinity"] is not None and m["binding_affinity"] <= floor_nm]
    if not eligible:
        return [], True
    ranked = sorted(eligible, key=lambda m: m["binding_affinity"])
    return ranked[:budget], False


def score_panels(candidates, budget=BUDGET, panel_size=PANEL_SIZE, floor_nm=BINDER_FLOOR_NM):
    """Reconstruct panels, run the locked comparator at the test budget, and report the five quantities the
    brief asks for, treating any candidate the comparator did not pick as UNKNOWN (never as a confirmed
    negative). Returns cohort aggregates (safe to commit) and per-panel rows (keep local)."""
    panels, dropped = reconstruct_panels(candidates, panel_size)
    per_panel = []
    hits_in_three = 0
    known_positives_missed = 0
    complete_misses = 0
    abstentions = 0
    n_panels_with_positive = 0
    positives_in_panels = 0
    positives_in_abstained = 0
    candidates_in_panels = 0
    for pan in panels:
        members = pan["members"]
        candidates_in_panels += len(members)
        pos = sum(1 for m in members if m["recognized"])
        positives_in_panels += pos
        if pos:
            n_panels_with_positive += 1
        picks, abstained = comparator_pick(members, budget, floor_nm)
        hits = sum(1 for m in picks if m["recognized"])
        if abstained:
            abstentions += 1
            positives_in_abstained += pos
        else:
            hits_in_three += hits
            known_positives_missed += pos - hits
            if pos and hits == 0:
                complete_misses += 1
        per_panel.append(OrderedDict([
            ("patient", pan["patient"]), ("panel_index", pan["panel_index"]),
            ("candidates", len(members)), ("positives", pos),
            ("abstained", abstained), ("picked", [m["candidate"] for m in picks]),
            ("hits_in_three", hits)]))
    scored_panels = len(panels) - abstentions
    aggregate = OrderedDict([
        ("format", "qhl-vaccine-panels-aggregate/1"),
        ("made_utc", utc_now()),
        ("provenance", "computed locally from TESLA Table S4; the table is licensed and not redistributed, "
                       "and only these cohort-level aggregates are committed (no per-patient positive counts, "
                       "peptide sequences or HLA)."),
        ("reconstruction", OrderedDict([("panel_size", panel_size), ("order_key", CANDIDATE_COLUMN),
                                        ("rule", "consecutive non-overlapping panels by candidate id; "
                                                 "partial remainder dropped; outcome-blind"),
                                        ("labelled", "reconstructed")])),
        ("comparator", OrderedDict([("input", COMPARATOR_INPUT), ("direction", "ascending affinity (stronger "
                                    "binder first)"), ("budget", budget), ("binder_floor_nm", floor_nm),
                                    ("untested_candidates", "treated as UNKNOWN, not negative")])),
        ("denominators", OrderedDict([
            ("patients", len(set(m["patient"] for m in candidates))),
            ("panels", len(panels)), ("panels_scored", scored_panels),
            ("panels_abstained", abstentions), ("panels_with_a_positive", n_panels_with_positive),
            ("candidates_in_panels", candidates_in_panels),
            ("positives_in_panels", positives_in_panels),
            ("positives_in_abstained_panels", positives_in_abstained),
            ("dropped_candidates_in_partial_panels", dropped["dropped_candidates_in_partial_panels"]),
            ("dropped_positives_in_partial_panels", dropped["dropped_positives_in_partial_panels"])])),
        ("results", OrderedDict([
            ("hits_in_three", hits_in_three),
            ("known_positives_missed", known_positives_missed),
            ("complete_misses_panels_with_positive_but_zero_recovered", complete_misses),
            ("abstentions", abstentions)])),
        ("random_pick_reference_expected_hits", round(sum(
            min(budget, len(p["members"])) * sum(1 for m in p["members"] if m["recognized"]) / len(p["members"])
            for p in panels), 3)),
        ("ceiling_recoverable_in_scored_panels",
         sum(min(budget, r["positives"]) for r in per_panel if not r["abstained"])),
    ])
    return aggregate, per_panel


# ----------------------------------------------------------------- lock, shadow-mode, GPU proposal

def panels_lock():
    """Register the reconstruction rule and the single established comparator BEFORE any reveal, so the
    panels cannot be redefined and the comparator cannot be swapped after seeing the recovery. Commits the
    rule and the comparator spec only — never the panel membership, which derives from licensed data."""
    spec = OrderedDict([
        ("panel_size", PANEL_SIZE),
        ("order_key", CANDIDATE_COLUMN),
        ("reconstruction_rule", "consecutive non-overlapping panels by candidate id; partial remainder "
                                "dropped; outcome-blind (never reads VALIDATED)"),
        ("comparator_input", COMPARATOR_INPUT),
        ("comparator_direction", "ascending affinity"),
        ("budget", BUDGET),
        ("binder_floor_nm", BINDER_FLOOR_NM),
        ("outcome_column", OUTCOME_COLUMN),
        ("untested", "unknown; never scored as negative"),
        ("reported", ["hits_in_three", "known_positives_missed",
                      "complete_misses_panels_with_positive_but_zero_recovered", "abstentions",
                      "denominators"])])
    return OrderedDict([
        ("format", "qhl-vaccine-panels-lock/1"), ("made_utc", utc_now()),
        ("spec", spec), ("sha256", sha256_text(json.dumps(spec, sort_keys=True))),
        ("note", "Panel membership and per-panel outcomes are computed locally from licensed Table S4 and "
                 "are not committed; only this rule, the committed aggregate, and the verdict are.")])


def shadow_mode_protocol():
    """How a ranker would be adopted without acting on patients first: run it in shadow for a pre-set number
    of patients, compare its top-BUDGET to what was actually tested and to the recognition outcome, and only
    graduate it after it clears pre-registered criteria against the locked comparator."""
    return OrderedDict([
        ("name", "shadow-mode adoption"),
        ("stage_1_shadow", "For each new patient, the ranker produces its top-BUDGET list but it does NOT "
                           "change which candidates are synthesized or tested. The list is sealed and logged."),
        ("stage_2_compare", "Once the recognition assay reads out, compare the sealed top-BUDGET to the "
                            "outcome and to the locked MHC-I-binding comparator on the same candidates, per "
                            "patient, reporting hits-in-BUDGET, positives missed, and abstentions."),
        ("graduation_criteria", "Pre-registered before stage 1: a minimum number of shadow patients, and the "
                                "ranker must not be worse than the locked comparator on recovered positives "
                                "across those patients (paired, patient-clustered), with abstention honoured "
                                "as 'no confident pick' rather than a forced spend."),
        ("stop_rules", "Any patient where the ranker would have displaced a tested positive it ranked below "
                       "the budget is logged as a near-miss; a run of near-misses halts graduation."),
        ("never", "The shadow ranker never influences a real selection decision before graduation, and a "
                  "graduated ranker still reports per patient, never a single collapsed score."),
    ])


def gpu_proposal():
    """GPU is NOT needed for this benchmark: the locked comparator and the reconstruction are closed-form on
    a 608-row table and run in milliseconds on CPU. This records that, and frames any future GPU use as a
    separate, capped proposal the user approves first — nothing is rented here."""
    return OrderedDict([
        ("gpu_needed_for_this_benchmark", False),
        ("why", "the comparator is a sort of 608 rows and the panel metrics are counts; CPU is instant."),
        ("if_a_future_ranker_needed_a_gpu", OrderedDict([
            ("trigger", "only a learned sequence/structure ranker evaluated by leave-one-patient-out over "
                        "more patients than TESLA provides"),
            ("before_renting", "a named comparison, the CPU result to beat, and a spending cap the user "
                               "approves in advance"),
            ("rented_now", False)])),
    ])


# ----------------------------------------------------------------- local TESLA S4 loader (never committed)

def _read_xlsx(path):
    """Minimal dependency-free xlsx reader (stdlib zipfile + ElementTree): returns a list of header-keyed
    row dicts for the first worksheet. Used only on a local, licensed table under .data-cache/; nothing here
    adds a runtime dependency, so CI (which never touches the licensed file) needs no new package."""
    import zipfile
    import re
    import xml.etree.ElementTree as ET
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(f"{ns}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{ns}t")))
        names = [n for n in z.namelist() if re.match(r"xl/worksheets/sheet\d+\.xml$", n)]
        names.sort()
        ws = ET.fromstring(z.read(names[0]))

        def cell_value(c):
            t = c.get("t")
            if t == "inlineStr":
                istr = c.find(f"{ns}is")
                return "".join(tt.text or "" for tt in istr.iter(f"{ns}t")) if istr is not None else ""
            v = c.find(f"{ns}v")
            if v is None:
                return ""
            return shared[int(v.text)] if t == "s" else v.text

        def col_letters(ref):
            return re.match(r"([A-Z]+)", ref or "A").group(1)

        def col_num(letters):
            n = 0
            for ch in letters:
                n = n * 26 + (ord(ch) - 64)
            return n - 1

        rows = []
        for r in ws.iter(f"{ns}row"):
            cells = {}
            maxc = -1
            for c in r.findall(f"{ns}c"):
                idx = col_num(col_letters(c.get("r")))
                cells[idx] = cell_value(c)
                maxc = max(maxc, idx)
            rows.append([cells.get(i, "") for i in range(maxc + 1)])
    if not rows:
        return []
    header = rows[0]
    width = len(header)
    return [dict(zip(header, (row + [""] * width)[:width])) for row in rows[1:] if any(v != "" for v in row)]


def load_tesla_s4(path):
    """Build the candidate list from a local TESLA Table S4 xlsx. Reads patient, candidate id, the binary
    VALIDATED outcome, and the one comparator input (NetMHCpan affinity). The file is licensed and stays
    local; only aggregates are ever written to the repository."""
    rows = _read_xlsx(path)
    candidates = []
    for row in rows:
        aff = row.get(COMPARATOR_INPUT, "")
        try:
            aff = float(aff)
        except (TypeError, ValueError):
            aff = None
        candidates.append(OrderedDict([
            ("patient", str(row.get(PATIENT_COLUMN, "")).strip()),
            ("candidate", str(row.get(CANDIDATE_COLUMN, "")).strip()),
            ("recognized", str(row.get(OUTCOME_COLUMN, "")).strip() in ("1", "1.0", "TRUE", "True", "Yes", "YES")),
            ("binding_affinity", aff)]))
    return candidates


# ----------------------------------------------------------------- local loader (never committed input)

def load_local(path):
    """Read a per-patient JSON the user placed locally. Expected shape: a list of
    {patient, recognized:[0/1...], scores:{method:[...]}}. No validation of content beyond structure; the
    data stay local."""
    data = read_json(path)
    patients = []
    for p in data:
        patients.append(OrderedDict([
            ("patient", str(p["patient"])),
            ("recognized", [bool(x) for x in p["recognized"]]),
            ("scores", {m: [float(v) for v in vals] for m, vals in p["scores"].items()})]))
    return patients


# ----------------------------------------------------------------- commands

def command_audit(args):
    out = audit_record()
    write_json(EXP / "audit.json", out)
    print(json.dumps(out, indent=1))
    return 0


def command_demo(args):
    patients = synthetic_fixture()
    out = _run(patients, "SYNTHETIC fixture — public marginals only (6 patients, 608 candidates, 37 "
                         "positive); all per-patient splits, scores and method behaviour are invented")
    write_json(EXP / "demo-synthetic.json", out)
    print(json.dumps(OrderedDict([("per_patient", out["per_patient"]),
                                  ("summary", out["summary"]),
                                  ("paired", out["paired_top_method_vs_baseline"])]), indent=1))
    return 0


def command_score(args):
    path = Path(args.path)
    if not str(path.resolve()).startswith(str(LOCAL.resolve())) and ".data-cache" not in str(path):
        print("refusing: local TESLA-derived data must live under .data-cache/ (git-ignored).")
        return 2
    patients = load_local(path)
    out = _run(patients, f"local data at {path} (not committed)")
    write_json(LOCAL / "result.json", out)        # written under .data-cache, never committed
    print(json.dumps(OrderedDict([("per_patient", out["per_patient"]),
                                  ("summary", out["summary"]),
                                  ("paired", out["paired_top_method_vs_baseline"])]), indent=1))
    return 0


def command_separate(args):
    print(json.dumps(separability(), indent=1))
    return 0


def command_lock_panels(args):
    out = panels_lock()
    write_json(EXP / "panels-lock.json", out)       # committed: the rule + comparator spec, before the reveal
    print(json.dumps(out, indent=1))
    return 0


def command_panels(args):
    """Reconstruct ten-candidate panels from a local TESLA Table S4 and score the locked comparator. Writes
    cohort aggregates to the committed experiment folder and the per-panel breakdown under .data-cache
    (never committed). Refuses a path outside .data-cache/."""
    path = Path(args.path)
    if not str(path.resolve()).startswith(str(LOCAL.resolve())) and ".data-cache" not in str(path):
        print("refusing: the licensed TESLA table must live under .data-cache/ (git-ignored).")
        return 2
    candidates = load_tesla_s4(path)
    aggregate, per_panel = score_panels(candidates)
    write_json(EXP / "panels-aggregate.json", aggregate)    # cohort aggregates only — safe to commit
    write_json(LOCAL / "panels-breakdown.json", OrderedDict([   # per-panel detail — stays local
        ("made_utc", utc_now()), ("source", str(path)), ("per_panel", per_panel)]))
    print(json.dumps(aggregate, indent=1))
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("audit")
    sub.add_parser("demo")
    sub.add_parser("separate")
    sub.add_parser("lock-panels")
    sc = sub.add_parser("score")
    sc.add_argument("path")
    pn = sub.add_parser("panels")
    pn.add_argument("path")
    args = parser.parse_args(argv)
    return {"audit": command_audit, "demo": command_demo, "score": command_score,
            "separate": command_separate, "lock-panels": command_lock_panels,
            "panels": command_panels}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
