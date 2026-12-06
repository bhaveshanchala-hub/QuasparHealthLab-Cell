# helios-response-1: results on one page

Public data: GSE243545 (Szymura et al., Nat Commun 2024). Research use only. Exploratory. A before/after difference without a control arm is not a vaccine effect.

## Pairs

- GEO lists 9 patients. 8 have both time points at the sample level; LPL-006 has baseline only.
- LPL-008 was split by hashtag: 805 baseline cells, 866 follow-up, 61 both, 353 neither.
- Pairs reconstructed with at least 25 cells in each baseline half and at follow-up: tumor mature B 6; tumor plasma-like 1; tumor clone (all) 7.
- Tumor cells are the patient's dominant B-cell receptor clone. LPL-008 has 8 such cells before and 10 after, so it gives no usable tumor pair.
- Disagreement with the paper: for LPL-002 the heavy chain printed as the vaccine target (CGKHYYDSSSHNLGFDYW, Supplementary Fig. S2E, 'Clone 1 (Target)') is not the most frequent clone in GEO (CAKHYYDSGYNYLGYDYW). The other eight idiotype sequences are not public.
- GEO label quirk: GSM8337942 is titled LPL6_Post_BCR (treatment Post) but its files are named GSM8337942_Pre6.

## IGF1 (REPRODUCTION of a published result)

Verdict by the rule set beforehand: `not_reproduced_mature_b_differs`. Here, in tumor plasma-like cells the share expressing IGF1 fell from 37.6% to 31.2% (p = 0.38; the paper reports a rise); in tumor mature B cells the share expressing IGF1 rose from 1.6% to 2.9% (p = 0.011; the paper reports no change).

| Tumor population | Time | Cells | Cells with IGF1 | % expressing | Pooled value | Rank-sum p |
| --- | --- | --- | --- | --- | --- | --- |
| tumor plasma-like | before | 186 | 70 | 37.6% | 1.267 |  |
| tumor plasma-like | after | 445 | 139 | 31.2% | 1.256 | 0.3803 |
| tumor mature B | before | 1849 | 30 | 1.6% | 0.059 |  |
| tumor mature B | after | 1326 | 39 | 2.9% | 0.109 | 0.0111 |
| tumor clone (all) | before | 2484 | 129 | 5.2% | 0.248 |  |
| tumor clone (all) | after | 2680 | 222 | 8.3% | 0.464 | < 0.0001 |

- Per patient, plasma-like, with at least 25 cells at both time points: 3 patients; % expressing rose in 1 and fell in 2.
- Agrees with the paper: IGF1 is expressed mostly in plasma-like tumor cells and hardly in mature B tumor cells.
- Disagrees with the paper: no rise inside plasma-like tumor cells. A small rise in mature B tumor cells, which depends on where the marker-score margin is set.
- Composition, kept apart from RNA: plasma-like cells are 7.5% of tumor-clone cells before and 16.6% after. With each population's baseline share expressing IGF1 and the follow-up mix of populations, 9.2% of tumor-clone cells would express IGF1; 8.3% do. The rise across all tumor-clone cells is accounted for by the mix.
- Other label settings: margin 0.25: `not_reproduced_mature_b_differs`; margin 1.0: `not_reproduced_in_plasma_like`; tumor needs heavy and light chain: `not_reproduced_mature_b_differs`; lpl002 published target clone: `not_reproduced_mature_b_differs`.
- Published: increased in plasma cell-like clusters 5 and 10 (cluster 10 P = 0.018), not in B-cell clusters 0, 1 and 2. No numeric value is published, and the authors' cluster labels are not public, so these are marker-score groups, not their clusters. Pooled value: log2(1 + counts per 10,000), counts pooled over the population's cells.

## Held-out prediction test (exploratory)

**Primary: tumor mature B.** 6 patients, 1740 genes. Reading: `personal_model_lost_to_zero_change`.

| Predictor | Mean absolute error (log2) | Direction accuracy | Coverage |
| --- | --- | --- | --- |
| Zero change | 0.183 | n/a | 0.0% |
| Other patients' mean change | 0.211 | 47.0% | 56.2% |
| Personal (baseline RNA) | 0.218 | 57.6% | 66.4% |

Personal minus zero change: 0.035 (95% interval 0.019 to 0.047). Personal minus other patients' mean: 0.008 (-0.003 to 0.017).

| Patient | Cells A / B / follow-up | Noise threshold | Genes changed | Zero | Other patients | Personal |
| --- | --- | --- | --- | --- | --- | --- |
| LPL-001 | 353 / 353 / 460 | 0.50 | 456 of 1740 | 0.393 | 0.401 | 0.388 |
| LPL-002 | 200 / 200 / 290 | 0.50 | 5 of 1740 | 0.089 | 0.127 | 0.129 |
| LPL-003 | 80 / 80 / 151 | 0.50 | 47 of 1740 | 0.157 | 0.199 | 0.196 |
| LPL-005 | 105 / 105 / 217 | 0.50 | 12 of 1740 | 0.121 | 0.154 | 0.173 |
| LPL-007 | 117 / 117 / 60 | 0.50 | 17 of 1740 | 0.141 | 0.166 | 0.190 |
| LPL-009 | 27 / 27 / 141 | 0.59 | 37 of 1740 | 0.196 | 0.216 | 0.233 |

**Secondary: tumor clone (all).** 7 patients, 2359 genes. Reading: `personal_model_lost_to_zero_change`.

| Predictor | Mean absolute error (log2) | Direction accuracy | Coverage |
| --- | --- | --- | --- |
| Zero change | 0.203 | n/a | 0.0% |
| Other patients' mean change | 0.223 | 61.4% | 69.0% |
| Personal (baseline RNA) | 0.234 | 63.2% | 69.1% |

Personal minus zero change: 0.032 (95% interval 0.017 to 0.047). Personal minus other patients' mean: 0.011 (0.001 to 0.021).

| Patient | Cells A / B / follow-up | Noise threshold | Genes changed | Zero | Other patients | Personal |
| --- | --- | --- | --- | --- | --- | --- |
| LPL-001 | 475 / 475 / 1011 | 0.50 | 511 of 2359 | 0.351 | 0.371 | 0.398 |
| LPL-002 | 205 / 205 / 309 | 0.50 | 6 of 2359 | 0.092 | 0.133 | 0.145 |
| LPL-003 | 191 / 191 / 657 | 0.50 | 41 of 2359 | 0.129 | 0.162 | 0.150 |
| LPL-004 | 48 / 48 / 33 | 0.52 | 564 of 2359 | 0.371 | 0.370 | 0.401 |
| LPL-005 | 146 / 146 / 335 | 0.50 | 41 of 2359 | 0.131 | 0.131 | 0.144 |
| LPL-007 | 132 / 132 / 151 | 0.50 | 63 of 2359 | 0.155 | 0.148 | 0.155 |
| LPL-009 | 39 / 39 / 174 | 0.54 | 102 of 2359 | 0.190 | 0.247 | 0.249 |

## One row traced to its source

LPL-001, FOS (ENSG00000170345), tumor mature B:

- Before: GEO GSM7790714 (`GSM7790714_LPL1_Pre_matrix.mtx.gz`), tumor clone from GSM8337933; 706 cells; 3186 FOS UMIs of 2,646,694; value 3.7046.
- After: GEO GSM7790713 (`GSM7790713_LPL1_Post_matrix.mtx.gz`), tumor clone from GSM8337932; 460 cells; 320 FOS UMIs of 1,277,233; value 1.8096.
- Signed change: -1.8950 log2 units.
