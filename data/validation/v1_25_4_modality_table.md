# MiRAGE v1.25.4 Orthogonal Multi-Modality, Spike-In QC Stress Test, & Chronic / Independent-Library Null Validation (`EXT-04`)

Strictly separated from the blind pre-perturbation `EXT-02` holdout table (`D-01`, `D-02`).

## 1. Arm A.1 — `GSE140214` Purified Recombinant AGO2–miRNA RBNS Prep: 18M Spike-In Quarantine QC & `>97%` Single-Guide Replacement Stress Test

- **Assay Origin (`D-01`)**: Recombinant AGO2 overexpressed in HEK293T lysate, loaded *in vitro* with synthetic guide RNA, and affinity-purified for cell-free RBNS (McGeary et al., *Science* 2019). Explicitly **NOT** intracellular post-transfection HeLa `AGO2-IP` (`supportsIntracellularHeLaLoadingClaim = False`). Coupling these `>97%` purified compositions to HeLa `GSE140217` RNA-seq evaluates extreme asymptotic guide-replacement sensitivity only.

| Purified RBNS Prep (`GSE140214`) | Quarantined Spike-In / Marker Reads | Mapped Biological Pct | Purified Prep Guide Share | Blind `35%` Slope / RMSE | `>97%` Stress-Test Slope / RMSE |
|---|---:|---:|---:|---:|---:|
| `AGO2-miR-1` (recombinant HEK293T RBNS prep) | `17,957,187` | `100.00%` | `99.55%` | `1.9772` / `0.4455` | `0.8591` / `0.4504` |
| `AGO2-miR-155` (recombinant HEK293T RBNS prep) | `15,597,649` | `100.00%` | `97.73%` | `1.0188` / `0.2998` | `0.5385` / `0.3100` |

## 2. Arm A.2 — Intracellular Post-Transfection Small-RNA Exposure Oracle (`GSE196460` on `GSE197483` HEK293T)

| Study & Cohort | Intracellular Exposure Assay | Measured Perturbed Share | Blind `35%` Calib Slope / RMSE | Measured-Exposure Calib Slope / RMSE | Down / Up `Hits@20` (Measured) |
|---|---|---:|---:|---:|---:|
| `GSE197483` `HEK293T_miR-1` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`GSM5884621,GSM5884622`) | `80.83%` raw → `30.80%` AGO2 | `0.5764` / `0.3999` | `0.4722` / `0.4030` | `6.00` / `0.00` |
| `GSE197483` `HEK293T_miR-124` (HEK293T) | `GSE196460` Post-Tfx Small-RNA (`GSM5884623,GSM5884624`) | `3.47%` raw → `14.93%` AGO2 | `0.9581` / `0.4273` | `1.1405` / `0.4310` | `11.00` / `2.00` |

## 3. Arm B — 4N-UMI `AQ-seq` (`GSE310325`) vs Ligation `TruSeq` (`GSE303781`) Across 16 HeLa Acute Contrasts

- Shared mature guides quantified: `783` (`log10` abundance Spearman = `0.7925`).

| Baseline Small-RNA Modality | Loading Mode | Mean `Down Hits@20` | Mean `Up Hits@20` | Mean `Up ROC-AUC` | Mean `Calib Slope` |
|---|---|---:|---:|---:|---:|
| `GSE303781` Ligation `TruSeq` | `calibrated` ($R^{0.72}$) | `11.62` | `1.19` | `0.6629` | `1.0893` |
| `GSE310325` 4N-UMI `AQ-seq` (3 reps) | `5nt_linear` ($R^{1.0}$) | `11.69` | `1.06` | `0.6613` | `1.0693` |

## 4. Arm C — Chronic Precursor CRISPR KO (`GSE259373`/`GSE259374`), Honest 4-Clone Audit, & Zero-Demeaned 346-Allocation Independent-Library Empirical FPR

- **`MIR125B1` Single-Locus CRISPR KO**: `regimeBanner = secondary_transcriptional_remodeling_dominant`, deleted precursor loci = `['MIR125B1']`, direct-vs-background derepression Mann-Whitney AUC = `0.5377` ($\Delta\text{mean log}_2\text{FC} = +0.0349$), whole-transcriptome `>=1.5x` ROC-AUC (`primary` / `chronic`) = `0.4965` / `0.4593`.
- **Honest Un-Demeaned `GSE259373` 4-Clone Nested Audit (`D-02`, `demeaningApplied = False`)**: `4` true CRISPR KO clones (`A12, A13, A17, A22` x `2` passages = `8` columns collapsed by clone WLS), $\binom{4}{2} = 6$ labeled `2v2` clone allocations (`permAlpha005Attainable = False` at $N=4$ clones; un-demeaned analytic `q < 0.05` in `0/6`).
- **Zero-Demeaned 346-Allocation Independent-Library Empirical Reverse MiRAGE Null (`GSE140218`, `24` Unmodified Biological Libraries)**: `demeaningApplied = False`, `trueIndependentBiologicalLibraries = 24`, condition-and-batch-balanced `12v12` allocations evaluated = `346`, false-positive significant allocations (`BH-FDR q < 0.05`, empirical Wu-Smyth `camera_vif`) = `0/346` (`empirical familywise FPR = 0.0000`, `min q = 0.7007`).
