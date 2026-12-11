# Sample-size justification and sensitivity analysis

Machine-readable version: `sample-size.json`, produced by
`python src/partner_feasibility.py sample-size --write`. A test checks that the code reproduces it.

## What is being powered

**Endpoint.** For each donor group, the endpoint is the mean measured log2 fold change of Helios's 3 RNA-guided
picks minus the mean of the 3 drug-and-dose picks, at about 0.625 µM. Each pick set is chosen from the same 10
planned compounds. Negative values mean the RNA picks responded more strongly.

**Test.** A two-sided paired t test over donor groups, α = 0.05.

**Minimum important difference for a laboratory decision (MCID): 0.05 log2FC.**

- 0.05 log2FC is about 3.4% lower viability per chosen compound.
- It is about 30% of the 0.163 log2FC gap between drug-and-dose and the best possible 3 at this dose in
  development.
- Smaller differences would not change which compounds a laboratory tests.

## Where the numbers come from

The basis is development data. It is not independent evidence.

| Quantity | Value | Source |
|---|---|---|
| RNA − drug-and-dose at ~0.625 µM | −0.0070 [−0.0126, −0.0012] | cell-pick-1, 66 development donor groups, 20 panels per cell |
| Drug-and-dose mean of 3 | −1.482 | same |
| Best possible 3 (oracle) | −1.645 | same |
| Random 3 | −0.269 | same |
| SD of donor differences, averaged over 20 panels | 0.024 | backed out of the interval: half-width × √66 / 1.96 |
| SD with one panel per donor (upper bound) | 0.106 | 0.024 × √20, assuming panels independent |

A partner donor contributes **one** panel of 10, so 0.106 is the planning SD. The partner's true SD is unknown:
a different assay, model type or plate layout can make it larger. That uncertainty dominates the calculation.

## Donor groups needed

**Superiority:** donor groups needed for 80% power. The 90% figures are in the JSON.

| True benefit (log2FC) | SD 0.024 | SD 0.05 | SD 0.075 | **SD 0.106** |
|---|---|---|---|---|
| 0.007 (the retrospective estimate) | 95 | 403 | 903 | **1,802** |
| 0.025 | 10 | 34 | 73 | 144 |
| **0.05 (MCID)** | 5 | 10 | 20 | **38** |
| 0.10 | 3 | 5 | 7 | 11 |

**Equivalence within ±0.05:** donor groups needed for 80% power if the true benefit is zero.

| SD 0.024 | SD 0.05 | SD 0.075 | SD 0.106 |
|---|---|---|---|
| 4 | 11 | 21 | 41 |

**Smallest benefit detectable with 80% power, for a given number of donor groups:**

| Donor groups | SD 0.024 | SD 0.05 | SD 0.075 | SD 0.106 |
|---|---|---|---|---|
| 10 | 0.024 | 0.050 | 0.075 | 0.106 |
| 20 | 0.016 | 0.033 | 0.050 | 0.070 |
| 30 | 0.013 | 0.027 | 0.040 | 0.056 |
| 40 | 0.011 | 0.023 | 0.034 | 0.048 |
| 60 | 0.009 | 0.018 | 0.028 | 0.039 |

**Stress test: noisier partner assays.** These SDs are not observed anywhere. They are shown because an
organoid ATP assay may be noisier than pooled PRISM.

| SD | Needed for 0.05 | Detectable with 38 | Detectable with 20 |
|---|---|---|---|
| 0.15 | 73 | 0.070 | 0.099 |
| 0.20 | 128 | 0.093 | 0.132 |
| 0.25 | 199 | 0.117 | 0.165 |

## Recommendation

- **Confirmatory study: 38 eligible donor groups.** This gives 80% power for a 0.05 benefit at the planning SD.
  It also gives about 80% power to show equivalence within ±0.05 (41 needed) if there is no benefit.
- **Minimum useful study: 20 donor groups.** At the planning SD it can detect 0.07 and rule out a large
  benefit, but it cannot confirm a 0.05 benefit. Below 20, the analysis plan reports estimates only.
- **The retrospective effect (0.007) cannot be confirmed by any single partner.** It would need 95 to 1,802
  donor groups. The partner study answers a different, more useful question: is the benefit large enough to
  matter? If the real benefit is 0.007, the expected result is "no practically meaningful benefit". That is
  the correct conclusion for a laboratory.
- **The result always states what it could have detected.** The scorer reports the smallest benefit
  detectable at the SD actually observed. A null result from a noisy assay is therefore not read as evidence
  of no effect.

All of this assumes donor groups are independent, so models from one donor are averaged first. It also
assumes the frozen model is unchanged.
