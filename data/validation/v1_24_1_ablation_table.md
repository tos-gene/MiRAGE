# MiRAGE v1.24.1 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

## 1. Sequential Layer Progression (`L0` -> `L9`, Uncensored Gains & Losses)

| Layer | Model Key | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down >=1.5x Cands | Up >=1.5x Cands | Calib Slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `L0_Static_TargetScan` | `TargetScan` | 0.5088 | 0.0207 | 0.41 | 9.91 | NA | NA | NA |
| `L1_AGO2_Calibrated_Linear` | `Endogenous_Calibrated_Linear_TS` | 0.6390 | 0.0420 | 1.50 | 9.76 | NA | NA | NA |
| `L2_Loading_Competition_Only` | `loading_competition_only` | 0.6416 | 0.0473 | 1.96 | 9.94 | 10.89 | 0.00 | 1.1846 |
| `L3_Hamiltonian_Base_Raw` | `L3_Hamiltonian_Base_Raw` | 0.6428 | 0.0479 | 2.04 | 9.37 | 1.50 | 0.00 | 1.4894 |
| `L4_Plus_CDS_Sweep_Raw` | `L4_Plus_CDS_Sweep_Raw` | 0.6431 | 0.0477 | 2.04 | 9.44 | 0.46 | 0.00 | 1.9499 |
| `L5_Plus_KD_Orthogonal_S3_Raw` | `L5_Plus_KD_Orthogonal_S3_Raw` | 0.6417 | 0.0449 | 1.36 | 10.12 | 0.82 | 0.00 | 1.9674 |
| `L6_Plus_Nonconserved_Sponge_S1_Raw` | `L6_Plus_Nonconserved_Sponge_S1_Raw` | 0.6417 | 0.0449 | 1.36 | 10.08 | 0.75 | 0.00 | 1.9837 |
| `L7_Full_Canonical_v1_24_1` | `continuous_langmuir_v1_24_1` | 0.6418 | 0.0450 | 1.36 | 10.01 | 12.54 | 0.00 | 1.0531 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6411 | 0.0431 | 1.50 | 10.26 | 12.04 | 0.00 | 1.0706 |
| `L9_Plus_Lineage_Stoichiometry_Probe` | `L9_Plus_Lineage_Stoichiometry_Probe` | 0.6418 | 0.0446 | 1.36 | 10.01 | 12.57 | 0.00 | 1.0541 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0004 (15/13/0) | +0.0003 (13/15/0) | -0.25 (1/8/19) | -0.04 (5/7/16) | +0.2462 (20/8/0) |
| `drop_KD_Orthogonal_S3` | -0.0012 (9/19/0) | -0.0026 (7/21/0) | -0.64 (2/12/14) | +0.68 (15/4/9) | +0.0122 (18/10/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0001 (11/17/0) | +0.0000 (12/16/0) | +0.00 (1/1/26) | -0.07 (1/3/24) | +0.0077 (17/11/0) |
| `drop_Amplitude_Calibration` | +0.0001 (4/17/7) | +0.0000 (5/16/7) | +0.00 (0/0/28) | -0.07 (1/3/24) | -0.9306 (21/7/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` FWL Post-Binding Efficacy)

- **Stage-A Occupancy Invariants**: RBNS hierarchy = `True`, 5-nt steric clash co-occupancy = `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`.
- **Stage-B FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts)**: mean FWL Spearman = `+0.034444` (`95% CI = [0.014854, 0.054034]`), positive contrasts = `19/28`, cluster sign-flip two-sided `p = 0.001953`.
