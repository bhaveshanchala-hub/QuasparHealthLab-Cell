"""Synthetic tables for tests, the smoke check and the latency harness. Values come from a seeded generator;
nothing here is, or is derived from, a real person or a real assay."""
import random

FIELDS = ("candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,predicted_binding_nm,"
          "tumor_expression,tumor_expression_units,mhc_allele,binding_stability,frac_hydrophobic,agretopicity,"
          "foreignness")


def candidates_csv(n=20, patient="SYNTH-P01", specimen="SYNTH-S1", seed=1, prefix="SYNTHETIC-T"):
    """A synthetic candidate table. Values are drawn from a seeded generator; nothing here is real."""
    rng = random.Random(seed)
    rows = [FIELDS]
    for i in range(1, n + 1):
        call = lambda: rng.choice(["yes", "no", ""])
        rows.append(",".join(str(x) for x in (
            f"{prefix}{i:04d}", patient, specimen, call(), call(), call(), round(rng.uniform(20, 3000), 1),
            round(rng.uniform(0, 80), 1), "tpm", rng.choice(["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:01"]),
            round(rng.uniform(0.2, 4), 2), round(rng.uniform(0.2, 0.7), 2), round(rng.uniform(0.05, 3), 2),
            round(rng.uniform(0, 0.5), 2))))
    return "\r\n".join(rows) + "\r\n"


def outcomes_csv(ids, states, patient="SYNTH-P01", specimen="SYNTH-S1", dataset="post_vaccination_readout",
                 assay="IFN-gamma ELISPOT", time_point="week 12 after first dose", source="Synthetic assay run A"):
    head = ("candidate_id,patient,specimen,result_state,value,qc_status,endpoint_dataset,assay,time_point,threshold,"
            "units,selection_method,source")
    value = {"tested_positive": "180", "tested_negative": "9"}
    rows = [head]
    for cid, state in zip(ids, states):
        qc = "fail" if state == "failed_qc" else "pass" if state.startswith("tested") else "not_reported"
        rows.append(f"{cid},{patient},{specimen},{state},{value.get(state, '')},{qc},{dataset},{assay},"
                    f"{time_point},50,sfu_per_1e6_cells,all_targets_tested,{source}")
    return "\r\n".join(rows) + "\r\n"
