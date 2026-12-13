# External comparisons of directional Hits@20 (Canonical Full Model vs Legacy Uncalibrated CL & Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted))

Extra observed 1.5-fold hits per 20 candidates versus AGO2-calibrated linear TargetScan.
Each cell averages the guide contrasts within a study; the contrasts share controls.
Note (`officialExecuted = False`): Upstream `major-lab/mirbooking` C/Meson/GLib CLI binary was not executed in this environment; mass-action comparator scores below come from MiRAGE's internal Weill 2015 stoichiometric equation baseline and must NOT be cited as official `major-lab/mirbooking` execution.

| Study | Loading only, up | Full model (Canonical), up | Legacy v1.22 uncal CL, up | Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted), up | Loading only, down | Full model (Canonical), down | Legacy v1.22 uncal CL, down | Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted), down |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE52530 | +1.50 | +0.00 | -1.00 | -0.50 | +1.00 | +1.50 | +1.00 | +0.00 |
| GSE197483 | +1.00 | +0.50 | +0.50 | +0.00 | -1.00 | -1.00 | -2.50 | -2.00 |

## Held-Out Layer Ablation Ladder (`paper_benchmark_v1_25_4` & Drop-One LOLO)

| Cohort | `L2` Loading-Only (Up/Down Hits@20) | `L6` Uncal Raw (Up/Down Hits@20, Up >=1.5x Cands) | `L7` Canonical (Up/Down Hits@20, Up >=1.5x Cands) | `L7 - CDS` (Up/Down) | `L7 - S3` (Up/Down) | `L7 - S1` (Up/Down) | `L8` Ribosome Probe (Up/Down) | `L9` Lineage Stoich (Up/Down) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HeLa_miR-124` (GSE52530) | 8.00 / 16.00 | 7.00 / 16.00 (cands=0) | 7.00 / 16.00 (cands=0) | 7.00 / 15.00 | 7.00 / 13.00 | 7.00 / 16.00 | 7.00 / 14.00 | 7.00 / 16.00 |
| `HeLa_miR-155` (GSE52530) | 2.00 / 13.00 | 0.00 / 14.00 (cands=0) | 0.00 / 14.00 (cands=0) | 0.00 / 14.00 | 0.00 / 15.00 | 0.00 / 14.00 | 1.00 / 11.00 | 0.00 / 14.00 |
| `HEK293T_miR-1` (GSE197483) | 0.00 / 8.00 | 0.00 / 6.00 (cands=0) | 0.00 / 6.00 (cands=0) | 0.00 / 8.00 | 0.00 / 7.00 | 0.00 / 6.00 | 0.00 / 6.00 | 0.00 / 6.00 |
| `HEK293T_miR-124` (GSE197483) | 5.00 / 12.00 | 4.00 / 14.00 (cands=0) | 4.00 / 14.00 (cands=0) | 4.00 / 12.00 | 4.00 / 11.00 | 4.00 / 14.00 | 4.00 / 12.00 | 4.00 / 14.00 |

## Continuous Average Precision (`AP_down` / `AP_up`) & ROC-AUC Across All Evaluated Genes

| Cohort | Calibrated Linear TS (`AP_down` / `AP_up`) | Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted) (`AP_down` / `AP_up`) | Loading-Only `L2` (`AP_down` / `AP_up`) | Full Canonical `L7` (`AP_down` / `AP_up`) | `L9` Lineage Stoich (`AP_down` / `AP_up`) |
|---|---:|---:|---:|---:|---:|
| `HeLa_miR-124` (GSE52530) | 0.2554 / 0.1275 | 0.2301 / 0.1204 | 0.2540 / 0.1279 | 0.2530 / 0.1266 | 0.2519 / 0.1264 |
| `HeLa_miR-155` (GSE52530) | 0.2013 / 0.0471 | 0.1988 / 0.0460 | 0.2041 / 0.0469 | 0.2036 / 0.0467 | 0.2038 / 0.0467 |
| `HEK293T_miR-1` (GSE197483) | 0.1025 / 0.0224 | 0.0959 / 0.0225 | 0.1021 / 0.0225 | 0.0989 / 0.0225 | 0.0985 / 0.0225 |
| `HEK293T_miR-124` (GSE197483) | 0.1528 / 0.0496 | 0.1324 / 0.0480 | 0.1497 / 0.0499 | 0.1469 / 0.0509 | 0.1466 / 0.0509 |
