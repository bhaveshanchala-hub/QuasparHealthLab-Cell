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

    python src/vaccine_feasibility.py audit     # public facts, access status, registered design
    python src/vaccine_feasibility.py demo       # run the planner on the synthetic fixture (labelled synthetic)
    python src/vaccine_feasibility.py score PATH  # run the planner on a local per-patient table (not committed)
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("audit")
    sub.add_parser("demo")
    sc = sub.add_parser("score")
    sc.add_argument("path")
    args = parser.parse_args(argv)
    return {"audit": command_audit, "demo": command_demo, "score": command_score}[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
