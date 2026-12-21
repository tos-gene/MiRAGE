# MiRAGE v1.25.6 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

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
| `L7_Full_Canonical_v1_25_6` | `continuous_langmuir_v1_25_6` | 0.6414 | 0.0450 | 1.54 | 10.05 | 16.82 | 0.00 | 0.9668 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6403 | 0.0450 | 1.50 | 10.05 | 16.57 | 0.00 | 0.9694 |
| `L9_Plus_Lineage_Stoichiometry_Probe` | `L9_Plus_Lineage_Stoichiometry_Probe` | 0.6414 | 0.0450 | 1.54 | 10.05 | 16.64 | 0.00 | 0.9673 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0005 (14/14/0) | +0.0003 (14/14/0) | -0.11 (4/8/16) | +0.07 (6/5/17) | +0.2289 (21/7/0) |
| `drop_KD_Orthogonal_S3` | -0.0015 (7/21/0) | -0.0026 (8/20/0) | -0.46 (3/12/13) | +0.50 (14/7/7) | -0.0531 (13/15/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0001 (13/15/0) | -0.0001 (10/18/0) | +0.00 (1/1/26) | +0.04 (1/0/27) | +0.0069 (21/7/0) |
| `drop_Amplitude_Calibration` | -0.0000 (15/4/9) | -0.0000 (15/4/9) | +0.00 (0/0/28) | +0.00 (1/1/26) | -0.8824 (20/8/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` Exploratory Disjoint-Batch FWL Residual)

- **Stage-A Occupancy & Sequence-Derived GRCh38 3'UTR AU Control**: RBNS hierarchy = `True`, 5-nt / 7-nt steric clash co-occupancy = `0.0` / `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`, HeLa AGO2-RIP partial Spearman controlling `log2(TPM+1)` & real GRCh38 3'UTR AU (`N = 24` expressed RIP genes, `std(AU) = 0.107876`) = `0.25715` (`0` constant-`0.55` imputations).
- **Stage-B Exploratory FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts Across `G = 8` Disjoint Batches)**: mean FWL Spearman = `+0.030106` (`delete-1-batch block-jackknife t_7 95% CI = [0.017209, 0.043002]`), positive batches = `8/8`, exact $2^8 = 256$ disjoint-batch sign-flip two-sided `p = 0.0078125` (`exploratory_in_series_shared_control_batch_cluster_residual_not_confirmatory`).

## 4. Symmetric Out-of-Fold Amplitude Calibration Audit (28-Fold LOPO & 2-Fold Cross-Cell-Line LOCO)

All rows use closure on genes with baseline TPM >= 1. Audit fits use bounded nonlinear least squares with equal weight per contrast and unit initial gains. The fixed production gains are unchanged.

| Evaluation Regime | Mean Calib Slope | Mean RMSE (log2FC) | Down >=1.5x Cands | Down >=1.5x Precision |
|---|---:|---:|---:|---:|
| Fixed canonical (1.84 / 2.25, same evaluated-gene closure) | 0.9668 | 0.2981 | 16.57 | 0.5376 |
| **28-Fold Leave-One-Perturbation-Out (`LOPO OOF`, symmetric simplex closure)** | 0.9248 | 0.2983 | 23.96 | 0.4816 |
| **2-Fold Leave-One-Cell-Line-Out (`HeLa <-> HEK293FT LOCO`, symmetric simplex closure)** | 0.9320 | 0.2980 | 22.04 | 0.4828 |

## 5. Zero-Site Blind-Spot (`MRE_pert = 0`) Indirect Derepression Audit

| Model (Evaluated Strictly on Non-Targets `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Cands | Physiological `+0.25 log2FC` Precision |
|---|---:|---:|---:|---:|---:|
| Static TargetScan 8.0 (`0.0` blind spot) | 0.5000 | 0.0207 | 0.41 | 0.00 | NA |
| MiRAGE `loading_competition_only` (`L2` — Recommended Top-20 Derepression Screener) | 0.6389 | 0.0482 | 1.93 | 0.32 | 0.4444 |
| MiRAGE `v1.25.6` Physical Eviction Head (`calibrated_ago2_eviction_log2fc` on `MRE_pert = 0`) | 0.6403 | 0.0456 | 1.54 | 0.32 | 0.4444 |

## 6. Net and eviction predictions under historical presets, recomputed with the current solver (`v1.23.5` .. `v1.25.6`)

| Causal Head / Historical Preset | Down Hits@20 | Up Hits@20 | Up ROC-AUC | Up AP | Calib Slope |
|---|---:|---:|---:|---:|---:|
| `continuous_langmuir_v1_23_5` (Historical `v1.23.5`, 7-nt clash, additive CDS+S1, 1D `ln K_D` S3) | 10.12 | 1.39 | 0.6419 | 0.0451 | 0.9818 |
| `continuous_langmuir_v1_24_0` (Historical `v1.24.0`, 13-nt clash, additive CDS+S1, 1D `ln K_D` S3) | 10.08 | 1.46 | 0.6419 | 0.0453 | 0.9829 |
| `continuous_langmuir_v1_24_1` (Historical `v1.24.1`, 13-nt clash, R-07 non-overlapping CDS+S1, 1D `ln K_D` S3) | 10.08 | 1.54 | 0.6418 | 0.0452 | 0.9451 |
| `continuous_langmuir_v1_25_0` (Historical `v1.25.0`, 7-nt clash, bivariate flat-UTR S3) | 9.73 | 1.64 | 0.6433 | 0.0462 | 0.9864 |
| `continuous_langmuir_v1_25_1` (Historical `v1.25.1`, 7-nt clash, full-`L_UTR` decay S3) | 10.30 | 1.43 | 0.6412 | 0.0446 | 0.9558 |
| `continuous_langmuir_v1_25_2` (Historical `v1.25.2`, 7-nt clash, geometric-mean `d_bound` S3) | 10.05 | 1.54 | 0.6414 | 0.0450 | 0.9665 |
| `continuous_langmuir_v1_25_3` (Historical `v1.25.3`, 7-nt clash, pure `d_bound` S3 without closed-loop `L_UTR`) | 9.87 | 1.54 | 0.6420 | 0.0455 | 0.9759 |
| **`continuous_langmuir_v1_25_6` (Canonical Net Transcriptome Head, Tandem-APA closed-loop `L_UTR` + `d_bound` S3)** | **10.05** | **1.54** | **0.6414** | **0.0450** | **0.9668** |
| **`continuous_langmuir_v1_25_6_eviction` (Domain-Consistent Physical Eviction Derepression Head)** | 0.80 | **1.50** | **0.6358** | **0.0424** | 0.2118 |

## 7. Task-Specific Model Selection Guide (`L2` Top-20 Derepression Screener vs `L7` Coupled Transcriptome Physics)

- On these development contrasts the loading-only model recovers 1.96 upward hits per 20 predictions. Net L7 recovers 1.54. Interpret these as ranking results under the specified mimic fraction.
- The full model recovers 10.05 downward hits per 20 predictions. These results do not identify endogenous guide displacement or establish prospective performance.
