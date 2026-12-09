# MiRAGE v1.25.2 Orthogonal Multi-Modality & Chronic Validation (`EXT-04`)

Strictly separated from the blind pre-perturbation `EXT-02` holdout table (`Consensus 1 & 4`).

## 1. Arm A — Post-Perturbation Measured Exposure Oracle (`GSE140214` Real `AGO2-IP` & `GSE196460` Post-Tfx Small-RNA)

| Study & Cohort | Exposure Assay | Measured Perturbed Share | Blind `35%` Calib Slope / RMSE | Measured-Exposure Calib Slope / RMSE | Down / Up `Hits@20` (Measured) |
|---|---|---:|---:|---:|---:|
| `GSE140214` `AGO2-miR-1` (HeLa) | Empirical `AGO2-IP` (`100.00%` mapped) | `99.55%` | `1.9772` / `0.4455` | `0.8352` / `0.4518` | `17.00` / `0.00` |
| `GSE140214` `AGO2-miR-155` (HeLa) | Empirical `AGO2-IP` (`100.00%` mapped) | `97.73%` | `1.0188` / `0.2998` | `0.5223` / `0.3110` | `11.00` / `2.00` |
| `GSE197483` `HEK293T_miR-1` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`GSM5884621,GSM5884622`) | `80.83%` raw → `30.80%` AGO2 | `0.5764` / `0.3999` | `0.4722` / `0.4030` | `6.00` / `0.00` |
| `GSE197483` `HEK293T_miR-124` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`GSM5884623,GSM5884624`) | `3.47%` raw → `14.93%` AGO2 | `0.9581` / `0.4273` | `1.1405` / `0.4310` | `11.00` / `2.00` |

## 2. Arm B — 4N-UMI `AQ-seq` (`GSE310325`) vs Ligation `TruSeq` (`GSE303781`) Across 16 HeLa Acute Contrasts

- Shared mature guides quantified: `783` (`log10` abundance Spearman = `0.7925`).

| Baseline Small-RNA Modality | Loading Mode | Mean `Down Hits@20` | Mean `Up Hits@20` | Mean `Up ROC-AUC` | Mean `Calib Slope` |
|---|---|---:|---:|---:|---:|
| `GSE303781` Ligation `TruSeq` | `calibrated` ($R^{0.72}$) | `11.62` | `1.19` | `0.6629` | `1.0888` |
| `GSE310325` 4N-UMI `AQ-seq` (3 reps) | `5nt_linear` ($R^{1.0}$) | `11.69` | `1.06` | `0.6613` | `1.0688` |

## 3. Arm C — Chronic Precursor CRISPR KO (`GSE259373`/`GSE259374`) & Exact 70-Allocation Reverse Null Calibration

- **`MIR125B1` Single-Locus CRISPR KO**: `regimeBanner = secondary_transcriptional_remodeling_dominant`, deleted precursor loci = `['MIR125B1']`, direct-vs-background derepression Mann-Whitney AUC = `0.5377` ($\Delta\text{mean log}_2\text{FC} = +0.0349$), whole-transcriptome `>=1.5x` ROC-AUC (`primary` / `chronic`) = `0.4965` / `0.4599`.
- **Exact $\binom{8}{4} = 70$-Allocation Demeaned Reverse MiRAGE Null Calibration (`4v4` Balanced Split of `MIR125B1` KO Clones)**: distinct exchangeable allocations evaluated = `70`, false-positive significant allocations (`BH-FDR q < 0.05`) = `0/70` (`FPR = 0.0000`).
