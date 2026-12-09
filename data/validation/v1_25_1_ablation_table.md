# MiRAGE v1.25.1 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

## 1. Sequential Layer Progression (`L0` -> `L9`, Uncensored Gains & Losses)

| Layer | Model Key | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down >=1.5x Cands | Up >=1.5x Cands | Calib Slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `L0_Static_TargetScan` | `TargetScan` | 0.5088 | 0.0207 | 0.41 | 9.91 | NA | NA | NA |
| `L1_AGO2_Calibrated_Linear` | `Endogenous_Calibrated_Linear_TS` | 0.6390 | 0.0420 | 1.50 | 9.76 | NA | NA | NA |
| `L2_Loading_Competition_Only` | `loading_competition_only` | 0.6416 | 0.0473 | 1.96 | 9.94 | 10.89 | 0.00 | 1.1846 |
| `L3_Hamiltonian_Base_Raw` | `L3_Hamiltonian_Base_Raw` | 0.6428 | 0.0478 | 2.04 | 9.33 | 1.50 | 0.00 | 1.4895 |
| `L4_Plus_CDS_Sweep_Raw` | `L4_Plus_CDS_Sweep_Raw` | 0.6431 | 0.0477 | 2.04 | 9.44 | 0.46 | 0.00 | 1.9501 |
| `L5_Plus_KD_Orthogonal_S3_Raw` | `L5_Plus_KD_Orthogonal_S3_Raw` | 0.6413 | 0.0446 | 1.39 | 10.23 | 1.39 | 0.00 | 1.8126 |
| `L6_Plus_Nonconserved_Sponge_S1_Raw` | `L6_Plus_Nonconserved_Sponge_S1_Raw` | 0.6412 | 0.0446 | 1.43 | 10.26 | 1.29 | 0.00 | 1.8275 |
| `L7_Full_Canonical_v1_25_1` | `continuous_langmuir_v1_25_1` | 0.6414 | 0.0447 | 1.43 | 10.19 | 16.75 | 0.00 | 0.9703 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6402 | 0.0447 | 1.43 | 10.08 | 16.54 | 0.00 | 0.9727 |
| `L9_Plus_Lineage_Stoichiometry_Probe` | `L9_Plus_Lineage_Stoichiometry_Probe` | 0.6414 | 0.0447 | 1.43 | 10.19 | 16.46 | 0.00 | 0.9709 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0004 (15/13/0) | +0.0002 (13/15/0) | -0.25 (2/8/18) | +0.07 (7/4/17) | +0.2306 (21/7/0) |
| `drop_KD_Orthogonal_S3` | -0.0016 (7/21/0) | -0.0029 (7/21/0) | -0.57 (4/13/11) | +0.86 (17/5/6) | -0.0708 (12/16/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0001 (12/16/0) | +0.0000 (10/18/0) | +0.04 (1/0/27) | +0.04 (1/0/27) | +0.0069 (20/8/0) |
| `drop_Amplitude_Calibration` | +0.0001 (4/15/9) | +0.0000 (4/16/8) | +0.00 (0/0/28) | -0.07 (0/2/26) | -0.8572 (20/8/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` FWL Post-Binding Efficacy)

- **Stage-A Occupancy Invariants**: RBNS hierarchy = `True`, 5-nt / 7-nt steric clash co-occupancy = `0.0` / `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`.
- **Stage-B FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts)**: mean FWL Spearman = `+0.035258` (`95% CI = [0.01537, 0.055146]`), positive contrasts = `18/28`, cluster sign-flip two-sided `p = 0.001953`.

## 4. Out-of-Fold Amplitude Calibration Audit (28-Fold LOPO & 2-Fold Cross-Cell-Line LOCO)

| Evaluation Regime | Mean Calib Slope | Mean RMSE (log2FC) | Down >=1.5x Cands | Down >=1.5x Precision |
|---|---:|---:|---:|---:|
| Fixed Canonical (`1.84 / 2.25`) | 0.9703 | NA | 16.75 | 0.5606 |
| **28-Fold Leave-One-Perturbation-Out (`LOPO OOF`)** | 0.9339 | 0.2981 | 23.14 | 0.5197 |
| **2-Fold Leave-One-Cell-Line-Out (`HeLa <-> HEK293FT LOCO`)** | 0.9581 | 0.2980 | 20.32 | 0.5253 |

## 5. Zero-Site Blind-Spot (`MRE_pert = 0`) Indirect Derepression Audit

| Model (Evaluated Strictly on Non-Targets `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Cands | Physiological `+0.25 log2FC` Precision |
|---|---:|---:|---:|---:|---:|
| Static TargetScan 8.0 (`0.0` blind spot) | 0.5000 | 0.0207 | 0.41 | 0.00 | NA |
| MiRAGE `loading_competition_only` (`L2`) | 0.6389 | 0.0482 | 1.93 | 0.32 | 0.4444 |
| MiRAGE `v1.25.1` Physical Eviction Head (`calibrated_ago2_eviction_log2fc`) | 0.6400 | 0.0453 | 1.46 | 0.32 | 0.4444 |

## 6. Dual Causal Head & Historical Preset Comparison (`v1.24.1` vs `v1.25.0` vs `v1.25.1`)

| Causal Head / Historical Preset | Down Hits@20 | Up Hits@20 | Up ROC-AUC | Up AP | Calib Slope |
|---|---:|---:|---:|---:|---:|
| `continuous_langmuir_v1_24_1` (Historical `v1.24.1`, 13-nt clash, 1D `ln K_D` S3) | 10.08 | 1.43 | 0.6419 | 0.0451 | 0.9590 |
| `continuous_langmuir_v1_25_0` (Historical `v1.25.0`, 7-nt clash, bivariate flat-UTR S3) | 9.73 | 1.68 | 0.6433 | 0.0462 | 1.0044 |
| **`continuous_langmuir_v1_25_1` (Canonical Net Transcriptome Head)** | **10.19** | **1.43** | **0.6414** | **0.0447** | **0.9703** |
| **`continuous_langmuir_v1_25_1_eviction` (Physical AGO2-Eviction Derepression Head)** | 0.79 | **1.32** | **0.6343** | **0.0414** | 0.1063 |
