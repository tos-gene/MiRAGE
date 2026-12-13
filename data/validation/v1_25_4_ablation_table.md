# MiRAGE v1.25.4 Controlled Layer Ablation & Two-Stage Biophysical Audit (58 Libraries, 28 Perturbations)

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
| `L7_Full_Canonical_v1_25_4` | `continuous_langmuir_v1_25_4` | 0.6415 | 0.0450 | 1.54 | 10.12 | 16.00 | 0.00 | 0.9822 |
| `L8_Plus_Ribosome_Shielding_Probe` | `L8_Plus_Ribosome_Shielding_Probe` | 0.6404 | 0.0450 | 1.50 | 10.05 | 15.61 | 0.00 | 0.9851 |
| `L9_Plus_Lineage_Stoichiometry_Probe` | `L9_Plus_Lineage_Stoichiometry_Probe` | 0.6415 | 0.0450 | 1.54 | 10.12 | 15.82 | 0.00 | 0.9827 |

## 2. Leave-One-Layer-Out (LOLO) Marginal Contribution (`Full L7 - Ablated`)

| Dropped Component | Delta Up ROC-AUC (W/L/T) | Delta Up AP (W/L/T) | Delta Up Hits@20 (W/L/T) | Delta Down Hits@20 (W/L/T) | Delta Calib Slope |
|---|---:|---:|---:|---:|---:|
| `drop_CDS_30pct` | -0.0006 (14/14/0) | +0.0003 (14/14/0) | -0.11 (4/8/16) | +0.11 (7/5/16) | +0.2324 (21/7/0) |
| `drop_KD_Orthogonal_S3` | -0.0015 (7/21/0) | -0.0026 (8/20/0) | -0.46 (3/12/13) | +0.79 (14/5/9) | -0.0591 (12/16/0) |
| `drop_Nonconserved_Sponge_S1` | -0.0001 (13/15/0) | -0.0001 (10/18/0) | +0.00 (1/1/26) | -0.04 (1/2/25) | +0.0069 (20/8/0) |
| `drop_Amplitude_Calibration` | +0.0001 (2/17/9) | +0.0000 (3/17/8) | +0.00 (0/0/28) | +0.07 (3/1/24) | -0.8671 (20/8/0) |

## 3. Two-Stage Orthogonal Biophysical Audit (`Stage-A` Occupancy vs `Stage-B` Exploratory Disjoint-Batch FWL Residual)

- **Stage-A Occupancy & Sequence-Derived GRCh38 3'UTR AU Control**: RBNS hierarchy = `True`, 5-nt / 7-nt steric clash co-occupancy = `0.0` / `0.0`, 18-nt TNRC6 cooperativity gain = `+0.102839`, HeLa AGO2-RIP partial Spearman controlling `log2(TPM+1)` & real GRCh38 3'UTR AU (`N = 24` expressed RIP genes, `std(AU) = None`) = `0.25715` (`0` constant-`0.55` imputations).
- **Stage-B Exploratory FWL Occupancy-Conditioned Post-Binding Residual (`N = 28` Contrasts Across `G = None` Disjoint Batches)**: mean FWL Spearman = `+0.034062` (`delete-1-batch block-jackknife t_7 95% CI = [0.024949, 0.043175]`), positive batches = `None/None`, exact $2^8 = 256$ disjoint-batch sign-flip two-sided `p = 0.0078125` (`exploratory_in_series_shared_control_batch_cluster_residual_not_confirmatory`).

## 4. Symmetric Out-of-Fold Amplitude Calibration Audit (28-Fold LOPO & 2-Fold Cross-Cell-Line LOCO)

| Evaluation Regime | Mean Calib Slope | Mean RMSE (log2FC) | Down >=1.5x Cands | Down >=1.5x Precision |
|---|---:|---:|---:|---:|
| Fixed Canonical (`1.84 / 2.25`, Mock-referenced prior) | 0.9822 | NA | 16.00 | 0.5322 |
| **28-Fold Leave-One-Perturbation-Out (`LOPO OOF`, symmetric simplex closure)** | 0.9332 | 0.2980 | 22.71 | 0.4892 |
| **2-Fold Leave-One-Cell-Line-Out (`HeLa <-> HEK293FT LOCO`, symmetric simplex closure)** | 0.9595 | 0.2979 | 20.04 | 0.4959 |

## 5. Zero-Site Blind-Spot (`MRE_pert = 0`) Indirect Derepression Audit

| Model (Evaluated Strictly on Non-Targets `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Cands | Physiological `+0.25 log2FC` Precision |
|---|---:|---:|---:|---:|---:|
| Static TargetScan 8.0 (`0.0` blind spot) | 0.5000 | 0.0207 | 0.41 | 0.00 | NA |
| MiRAGE `loading_competition_only` (`L2` — Recommended Top-20 Derepression Screener) | 0.6389 | 0.0482 | 1.93 | 0.32 | 0.4444 |
| MiRAGE `v1.25.4` Physical Eviction Head (`calibrated_ago2_eviction_log2fc` on `MRE_pert = 0`) | 0.6403 | 0.0456 | 1.54 | 0.32 | 0.4444 |

## 6. Dual Causal Head & 8-Version Historical Preset Comparison (`v1.23.5` .. `v1.25.4`)

| Causal Head / Historical Preset | Down Hits@20 | Up Hits@20 | Up ROC-AUC | Up AP | Calib Slope |
|---|---:|---:|---:|---:|---:|
| `continuous_langmuir_v1_23_5` (Historical `v1.23.5`, 7-nt clash, additive CDS+S1, 1D `ln K_D` S3) | 10.12 | 1.39 | 0.6419 | 0.0451 | 0.9945 |
| `continuous_langmuir_v1_24_0` (Historical `v1.24.0`, 13-nt clash, additive CDS+S1, 1D `ln K_D` S3) | 10.08 | 1.46 | 0.6420 | 0.0453 | 0.9956 |
| `continuous_langmuir_v1_24_1` (Historical `v1.24.1`, 13-nt clash, R-07 non-overlapping CDS+S1, 1D `ln K_D` S3) | 10.05 | 1.54 | 0.6419 | 0.0453 | 0.9600 |
| `continuous_langmuir_v1_25_0` (Historical `v1.25.0`, 7-nt clash, bivariate flat-UTR S3) | 9.73 | 1.68 | 0.6433 | 0.0462 | 1.0044 |
| `continuous_langmuir_v1_25_1` (Historical `v1.25.1`, 7-nt clash, full-`L_UTR` decay S3) | 10.19 | 1.43 | 0.6414 | 0.0447 | 0.9703 |
| `continuous_langmuir_v1_25_2` (Historical `v1.25.2`, 7-nt clash, geometric-mean `d_bound` S3) | 10.12 | 1.54 | 0.6415 | 0.0450 | 0.9819 |
| `continuous_langmuir_v1_25_3` (Historical `v1.25.3`, 7-nt clash, pure `d_bound` S3 without closed-loop `L_UTR`) | 9.87 | 1.54 | 0.6421 | 0.0455 | 0.9922 |
| **`continuous_langmuir_v1_25_4` (Canonical Net Transcriptome Head, Tandem-APA closed-loop `L_UTR` + `d_bound` S3)** | **10.12** | **1.54** | **0.6415** | **0.0450** | **0.9822** |
| **`continuous_langmuir_v1_25_4_eviction` (Domain-Consistent Physical Eviction Derepression Head)** | 0.83 | **1.32** | **0.6344** | **0.0416** | -0.0017 |

## 7. Task-Specific Model Selection Guide (`L2` Top-20 Derepression Screener vs `L7` Coupled Transcriptome Physics)

- **Top-20 Indirect Derepression Candidate Selection (`Up Hits@20`)**: Use `loading_competition_only` (`L2`, `Up Hits@20 = 1.96`, `Up AP = 0.0473`). Under `35%` exogenous mimic loading with `f_eff = 0.85` and `tau = 2.5`, shared apo-AGO2 turnover bounds global endogenous guide eviction to `27.2%` (`~ +0.10 to +0.35 log2FC`), which is physically below a `1.5x` (`+0.585 log2FC`) amplitude threshold (`0` genes predicted `>= +0.585 log2FC` purely by passive eviction) while `L2` isolates pure high-affinity endogenous loading displacement.
- **Direct Repression Ranking (`Down Hits@20`), Whole-Transcriptome `Up ROC-AUC`, Quantitative Calibration, & 4-Arm Rescue**: Use `continuous_langmuir_v1_25_4` (`L7`, `Down Hits@20 = 10.12`, `Up ROC-AUC = 0.6415`, `Calib Slope = 0.9822`).
