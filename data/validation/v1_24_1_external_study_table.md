# External comparisons of directional Hits@20 (Canonical Full Model vs Legacy Uncalibrated CL & Stoichiometric miRBooking)

Extra observed 1.5-fold hits per 20 candidates versus AGO2-calibrated linear TargetScan.
Each cell averages the guide contrasts within a study; the contrasts share controls.

| Study | Loading only, up | Full model (Canonical), up | Legacy v1.22 uncal CL, up | Aligned miRBooking, up | Loading only, down | Full model (Canonical), down | Legacy v1.22 uncal CL, down | Aligned miRBooking, down |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| GSE52530 | +1.50 | +0.00 | -1.00 | -0.50 | +1.00 | +0.50 | +1.00 | +0.00 |
| GSE197483 | +1.00 | +0.50 | +0.50 | +0.00 | -1.00 | -1.00 | -2.50 | -2.00 |

## Held-Out Layer Ablation Ladder (`paper_benchmark_v1_24_1` & Drop-One LOLO)

| Cohort | `L2` Loading-Only (Up/Down Hits@20) | `L6` Uncal Raw (Up/Down Hits@20, Up >=1.5x Cands) | `L7` Canonical (Up/Down Hits@20, Up >=1.5x Cands) | `L7 - CDS` (Up/Down) | `L7 - S3` (Up/Down) | `L7 - S1` (Up/Down) | `L8` Ribosome Probe (Up/Down) | `L9` Lineage Stoich (Up/Down) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `HeLa_miR-124` (GSE52530) | 8.00 / 16.00 | 7.00 / 15.00 (cands=0) | 7.00 / 15.00 (cands=0) | 6.00 / 14.00 | 7.00 / 13.00 | 7.00 / 15.00 | 6.00 / 16.00 | 7.00 / 15.00 |
| `HeLa_miR-155` (GSE52530) | 2.00 / 13.00 | 0.00 / 13.00 (cands=0) | 0.00 / 13.00 (cands=0) | 0.00 / 13.00 | 0.00 / 15.00 | 0.00 / 13.00 | 0.00 / 12.00 | 0.00 / 13.00 |
| `HEK293T_miR-1` (GSE197483) | 0.00 / 8.00 | 0.00 / 6.00 (cands=0) | 0.00 / 6.00 (cands=0) | 0.00 / 7.00 | 0.00 / 7.00 | 0.00 / 6.00 | 0.00 / 6.00 | 0.00 / 6.00 |
| `HEK293T_miR-124` (GSE197483) | 5.00 / 12.00 | 4.00 / 13.00 (cands=0) | 4.00 / 14.00 (cands=0) | 4.00 / 13.00 | 4.00 / 11.00 | 4.00 / 14.00 | 4.00 / 15.00 | 4.00 / 14.00 |
