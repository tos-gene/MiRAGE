# MiRAGE v1.25.1 Orthogonal Multi-Modality & Chronic Validation (`EXT-04`)

Strictly separated from the blind pre-perturbation `EXT-02` holdout table (`Consensus 1 & 4`).

## 1. Arm A — Post-Perturbation Measured Exposure Oracle (`GSE140214` Real `AGO2-IP` & `GSE196460` Post-Tfx Small-RNA)

| Study & Cohort | Exposure Assay | Measured Perturbed Share | Blind `35%` Calib Slope / RMSE | Measured-Exposure Calib Slope / RMSE | Down / Up `Hits@20` (Measured) |
|---|---|---:|---:|---:|---:|
| `GSE140214` `AGO2-miR-1` (HeLa) | Empirical `AGO2-IP` (`100.00%` mapped) | `99.55%` | `1.9303` / `0.4449` | `1.0894` / `0.4343` | `17.00` / `0.00` |
| `GSE140214` `AGO2-miR-155` (HeLa) | Empirical `AGO2-IP` (`100.00%` mapped) | `97.73%` | `1.0118` / `0.2998` | `0.7024` / `0.3018` | `12.00` / `2.00` |
| `GSE197483` `HEK293T_miR-1` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`GSM5884621,GSM5884622`) | `80.83%` raw → `48.37%` AGO2 | `0.5761` / `0.3999` | `0.5246` / `0.4018` | `6.00` / `0.00` |
| `GSE197483` `HEK293T_miR-124` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`GSM5884623,GSM5884624`) | `3.47%` raw → `2.91%` AGO2 | `0.9470` / `0.4273` | `1.2081` / `0.4305` | `11.00` / `2.00` |

## 2. Arm B — 4N-UMI `AQ-seq` (`GSE310325`) vs Ligation `TruSeq` (`GSE303781`) Across 16 HeLa Acute Contrasts

- Shared mature guides quantified: `783` (`log10` abundance Spearman = `0.7925`).

| Baseline Small-RNA Modality | Loading Mode | Mean `Down Hits@20` | Mean `Up Hits@20` | Mean `Up ROC-AUC` | Mean `Calib Slope` |
|---|---|---:|---:|---:|---:|
| `GSE303781` Ligation `TruSeq` | `calibrated` ($R^{0.72}$) | `11.69` | `1.06` | `0.6625` | `1.0742` |
| `GSE310325` 4N-UMI `AQ-seq` (3 reps) | `5nt_linear` ($R^{1.0}$) | `11.81` | `1.00` | `0.6609` | `1.0546` |

## 3. Arm C — Chronic Precursor CRISPR KO (`GSE259373`/`GSE259374`) & Exact 70-Allocation Reverse Null Calibration

- **`MIR125B1` Single-Locus CRISPR KO**: `regimeBanner = secondary_transcriptional_remodeling_dominant`, deleted precursor loci = `['MIR125B1']`, direct-vs-background derepression Mann-Whitney AUC = `0.5377` ($\Delta\text{mean log}_2\text{FC} = +0.0349$), whole-transcriptome `>=1.5x` ROC-AUC (`primary` / `chronic`) = `0.4970` / `0.4586`.
- **Exact $\binom{8}{4} = 70$-Allocation Demeaned Reverse MiRAGE Null Calibration (`4v4` Balanced Split of `MIR125B1` KO Clones)**: distinct exchangeable allocations evaluated = `70`, false-positive significant allocations (`BH-FDR q < 0.05`) = `0/70` (`FPR = 0.0000`).
