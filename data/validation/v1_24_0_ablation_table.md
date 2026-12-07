# MiRAGE v1.24.0 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

## 1. Sequential Layer Progression (`L0` -> `L8`, Uncensored Gains & Losses)

| Layer | Model Key | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down >=1.5x Cands | Up >=1.5x Cands | Calib Slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `L0_Static_TargetScan` | `TargetScan` | 0.5088 | 0.0207 | 0.41 | 9.91 | NA | NA | NA |
| `L1_AGO2_Calibrated_Linear` | `Endogenous_Calibrated_Linear_TS` | 0.6343 | 0.0419 | 1.46 | 9.76 | NA | NA | NA |
| `L2_Loading_Competition_Only` | `loading_competition_only` | 0.6368 | 0.0468 | 2.00 | 9.94 | 10.96 | 0.00 | 1.1834 |
| `L3_Hamiltonian_Base_Raw` | `L3_Hamiltonian_Base_Raw` | 0.6366 | 0.0419 | 1.36 | 10.08 | 5.68 | 0.00 | 1.4215 |
| `L4_Plus_CDS_Sweep_Raw` | `L4_Plus_CDS_Sweep_Raw` | 0.6365 | 0.0415 | 1.32 | 10.05 | 2.79 | 0.00 | 1.7967 |
| `L5_Plus_KD_Orthogonal_S3_Raw` | `L5_Plus_KD_Orthogonal_S3_Raw` | 0.6368 | 0.0447 | 1.39 | 10.08 | 0.82 | 0.00 | 1.9639 |
| `L6_Plus_Nonconserved_Sponge_S1_Raw` | `L6_Plus_Nonconserved_Sponge_S1_Raw` | 0.6368 | 0.0446 | 1.36 | 10.12 | 0.75 | 0.00 | 1.9800 |
| `L7_Full_Canonical_v1_24_0` | `continuous_langmuir_v1_24_0` | 0.6369 | 0.0446 | 1.36 | 10.08 | 12.54 | 0.00 | 1.0711 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6369 | 0.0446 | 1.36 | 10.08 | 12.54 | 0.00 | 1.0711 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0005 (15/13/0) | +0.0003 (13/15/0) | -0.18 (3/8/17) | +0.07 (7/6/15) | +0.2494 (20/8/0) |
| `drop_KD_Orthogonal_S3` | +0.0005 (20/8/0) | +0.0031 (22/6/0) | +0.04 (3/4/21) | +0.07 (7/6/15) | +0.0969 (13/15/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0000 (8/20/0) | -0.0001 (9/19/0) | -0.04 (0/1/27) | +0.04 (1/0/27) | +0.0086 (15/13/0) |
| `drop_Amplitude_Calibration` | +0.0001 (3/17/8) | +0.0000 (4/16/8) | +0.00 (0/0/28) | -0.04 (2/3/23) | -0.9089 (21/7/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` FWL Post-Binding Efficacy)

- **Stage-A Occupancy Invariants**: RBNS hierarchy = `True`, 5-nt steric clash co-occupancy = `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`.
- **Stage-B FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts)**: mean FWL Spearman = `+0.032571` (`95% CI = [0.014914, 0.050228]`), positive contrasts = `20/28`, cluster sign-flip two-sided `p = 0.001465`.
