# MiRAGE v1.25.2 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

## 1. Sequential Layer Progression (`L0` -> `L9`, Uncensored Gains & Losses)

| Layer | Model Key | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down >=1.5x Cands | Up >=1.5x Cands | Calib Slope |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `L0_Static_TargetScan` | `TargetScan` | 0.5088 | 0.0207 | 0.41 | 9.91 | NA | NA | NA |
| `L1_AGO2_Calibrated_Linear` | `Endogenous_Calibrated_Linear_TS` | 0.6390 | 0.0420 | 1.50 | 9.76 | NA | NA | NA |
| `L2_Loading_Competition_Only` | `loading_competition_only` | 0.6416 | 0.0473 | 1.96 | 9.94 | 10.89 | 0.00 | 1.1846 |
| `L3_Hamiltonian_Base_Raw` | `L3_Hamiltonian_Base_Raw` | 0.6428 | 0.0478 | 2.04 | 9.33 | 1.50 | 0.00 | 1.4895 |
| `L4_Plus_CDS_Sweep_Raw` | `L4_Plus_CDS_Sweep_Raw` | 0.6431 | 0.0477 | 2.04 | 9.44 | 0.46 | 0.00 | 1.9501 |
| `L5_Plus_KD_Orthogonal_S3_Raw` | `L5_Plus_KD_Orthogonal_S3_Raw` | 0.6415 | 0.0450 | 1.54 | 10.08 | 1.11 | 0.00 | 1.8344 |
| `L6_Plus_Nonconserved_Sponge_S1_Raw` | `L6_Plus_Nonconserved_Sponge_S1_Raw` | 0.6414 | 0.0450 | 1.54 | 10.05 | 1.11 | 0.00 | 1.8493 |
| `L7_Full_Canonical_v1_25_2` | `continuous_langmuir_v1_25_2` | 0.6415 | 0.0450 | 1.54 | 10.12 | 16.00 | 0.00 | 0.9819 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6404 | 0.0450 | 1.50 | 10.05 | 15.61 | 0.00 | 0.9848 |
| `L9_Plus_Lineage_Stoichiometry_Probe` | `L9_Plus_Lineage_Stoichiometry_Probe` | 0.6415 | 0.0450 | 1.54 | 10.12 | 15.86 | 0.00 | 0.9826 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0006 (14/14/0) | +0.0003 (14/14/0) | -0.11 (4/8/16) | +0.11 (7/5/16) | +0.2328 (21/7/0) |
| `drop_KD_Orthogonal_S3` | -0.0015 (7/21/0) | -0.0026 (8/20/0) | -0.46 (3/12/13) | +0.79 (14/5/9) | -0.0592 (12/16/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0001 (13/15/0) | -0.0001 (10/18/0) | +0.00 (1/1/26) | -0.04 (1/2/25) | +0.0069 (20/8/0) |
| `drop_Amplitude_Calibration` | +0.0001 (2/17/9) | +0.0000 (3/17/8) | +0.00 (0/0/28) | +0.07 (3/1/24) | -0.8674 (20/8/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` FWL Post-Binding Efficacy)

- **Stage-A Occupancy Invariants**: RBNS hierarchy = `True`, 5-nt / 7-nt steric clash co-occupancy = `0.0` / `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`.
- **Stage-B FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts)**: mean FWL Spearman = `+0.144472` (`95% CI = [0.11589, 0.173054]`), positive contrasts = `28/28`, cluster sign-flip two-sided `p = 0.000244`.

## 4. Out-of-Fold Amplitude Calibration Audit (28-Fold LOPO & 2-Fold Cross-Cell-Line LOCO)

| Evaluation Regime | Mean Calib Slope | Mean RMSE (log2FC) | Down >=1.5x Cands | Down >=1.5x Precision |
|---|---:|---:|---:|---:|
| Fixed Canonical (`1.84 / 2.25`) | 0.9819 | NA | 16.00 | 0.5322 |
| **28-Fold Leave-One-Perturbation-Out (`LOPO OOF`)** | 0.9381 | 0.2982 | 22.64 | 0.4869 |
| **2-Fold Leave-One-Cell-Line-Out (`HeLa <-> HEK293FT LOCO`)** | 0.9628 | 0.2981 | 19.79 | 0.5009 |

## 5. Zero-Site Blind-Spot (`MRE_pert = 0`) Indirect Derepression Audit

| Model (Evaluated Strictly on Non-Targets `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Cands | Physiological `+0.25 log2FC` Precision |
|---|---:|---:|---:|---:|---:|
| Static TargetScan 8.0 (`0.0` blind spot) | 0.5000 | 0.0207 | 0.41 | 0.00 | NA |
| MiRAGE `loading_competition_only` (`L2`) | 0.6389 | 0.0482 | 1.93 | 0.32 | 0.4444 |
| MiRAGE `v1.25.2` Physical Eviction Head (`calibrated_ago2_eviction_log2fc` on `MRE_pert = 0`) | 0.6403 | 0.0456 | 1.54 | 0.32 | 0.4444 |

## 6. Dual Causal Head & Historical Preset Comparison (`v1.24.1` vs `v1.25.0` vs `v1.25.1` vs `v1.25.2`)

| Causal Head / Historical Preset | Down Hits@20 | Up Hits@20 | Up ROC-AUC | Up AP | Calib Slope |
|---|---:|---:|---:|---:|---:|
| `continuous_langmuir_v1_24_1` (Historical `v1.24.1`, 13-nt clash, 1D `ln K_D` S3) | 10.08 | 1.43 | 0.6419 | 0.0451 | 0.9590 |
| `continuous_langmuir_v1_25_0` (Historical `v1.25.0`, 7-nt clash, bivariate flat-UTR S3) | 9.73 | 1.68 | 0.6433 | 0.0462 | 1.0044 |
| `continuous_langmuir_v1_25_1` (Historical `v1.25.1`, 7-nt clash, full-`L_UTR` decay S3) | 10.19 | 1.43 | 0.6414 | 0.0447 | 0.9703 |
| **`continuous_langmuir_v1_25_2` (Canonical Net Transcriptome Head, `d_bound` S3)** | **10.12** | **1.54** | **0.6415** | **0.0450** | **0.9819** |
| **`continuous_langmuir_v1_25_2_eviction` (Domain-Consistent Physical Eviction Derepression Head)** | 0.83 | **1.32** | **0.6344** | **0.0416** | -0.0017 |
