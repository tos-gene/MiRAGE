# MiRAGE v1.25.0 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

## 1. Sequential Layer Progression (`L0` -> `L9`, Uncensored Gains & Losses)

| Layer | Model Key | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down >=1.5x Cands | Up >=1.5x Cands | Calib Slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `L0_Static_TargetScan` | `TargetScan` | 0.5088 | 0.0207 | 0.41 | 9.91 | NA | NA | NA |
| `L1_AGO2_Calibrated_Linear` | `Endogenous_Calibrated_Linear_TS` | 0.6390 | 0.0420 | 1.50 | 9.76 | NA | NA | NA |
| `L2_Loading_Competition_Only` | `loading_competition_only` | 0.6416 | 0.0473 | 1.96 | 9.94 | 10.89 | 0.00 | 1.1846 |
| `L3_Hamiltonian_Base_Raw` | `L3_Hamiltonian_Base_Raw` | 0.6428 | 0.0479 | 2.04 | 9.37 | 1.50 | 0.00 | 1.4894 |
| `L4_Plus_CDS_Sweep_Raw` | `L4_Plus_CDS_Sweep_Raw` | 0.6431 | 0.0477 | 2.04 | 9.44 | 0.46 | 0.00 | 1.9499 |
| `L5_Plus_KD_Orthogonal_S3_Raw` | `L5_Plus_KD_Orthogonal_S3_Raw` | 0.6433 | 0.0462 | 1.61 | 9.73 | 0.68 | 0.00 | 1.8757 |
| `L6_Plus_Nonconserved_Sponge_S1_Raw` | `L6_Plus_Nonconserved_Sponge_S1_Raw` | 0.6433 | 0.0462 | 1.64 | 9.76 | 0.64 | 0.00 | 1.8909 |
| `L7_Full_Canonical_v1_25_0` | `continuous_langmuir_v1_25_0` | 0.6433 | 0.0462 | 1.68 | 9.73 | 13.50 | 0.00 | 1.0043 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6433 | 0.0462 | 1.61 | 9.73 | 13.54 | 0.00 | 1.0059 |
| `L9_Plus_Lineage_Stoichiometry_Probe` | `L9_Plus_Lineage_Stoichiometry_Probe` | 0.6433 | 0.0462 | 1.64 | 9.73 | 13.50 | 0.00 | 1.0049 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0004 (15/13/0) | +0.0007 (17/11/0) | +0.00 (2/4/22) | +0.18 (9/4/15) | +0.2370 (21/7/0) |
| `drop_KD_Orthogonal_S3` | +0.0003 (15/13/0) | -0.0014 (10/18/0) | -0.32 (3/9/16) | +0.39 (11/9/8) | -0.0367 (12/16/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0001 (13/15/0) | -0.0000 (15/13/0) | +0.04 (1/0/27) | +0.04 (2/1/25) | +0.0071 (18/10/0) |
| `drop_Amplitude_Calibration` | +0.0000 (3/19/6) | +0.0000 (4/18/6) | +0.04 (1/0/27) | -0.04 (1/2/25) | -0.8866 (20/8/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` FWL Post-Binding Efficacy)

- **Stage-A Occupancy Invariants**: RBNS hierarchy = `True`, 5-nt steric clash co-occupancy = `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`.
- **Stage-B FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts)**: mean FWL Spearman = `+0.034844` (`95% CI = [0.013283, 0.056405]`), positive contrasts = `21/28`, cluster sign-flip two-sided `p = 0.002441`.

## 4. Out-of-Fold Amplitude Calibration Audit (28-Fold LOPO & 2-Fold Cross-Cell-Line LOCO)

| Evaluation Regime | Mean Calib Slope | Mean RMSE (log2FC) | Down >=1.5x Cands | Down >=1.5x Precision |
|---|---:|---:|---:|---:|
| Fixed Canonical (`1.84 / 2.25`) | 1.0043 | NA | 13.50 | 0.5504 |
| **28-Fold Leave-One-Perturbation-Out (`LOPO OOF`)** | 0.9449 | 0.2986 | 21.89 | 0.4652 |
| **2-Fold Leave-One-Cell-Line-Out (`HeLa <-> HEK293FT LOCO`)** | 0.9710 | 0.2985 | 18.75 | 0.4581 |

## 5. Zero-Site Blind-Spot (`MRE_pert = 0`) Indirect Derepression Audit

| Model (Evaluated Strictly on Non-Targets `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Cands | Physiological `+0.25 log2FC` Precision |
|---|---:|---:|---:|---:|---:|
| Static TargetScan 8.0 (`0.0` blind spot) | 0.5000 | 0.0207 | 0.41 | 0.00 | NA |
| MiRAGE `loading_competition_only` (`L2`) | 0.6389 | 0.0482 | 1.93 | 0.32 | 0.4444 |
| MiRAGE `v1.25.0` Physical Eviction (`calibrated_ago2_eviction_log2fc`) | 0.6422 | 0.0468 | 1.64 | 0.32 | 0.4444 |
