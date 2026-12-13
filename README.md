# MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator (`v1.25.4`)

![Version](https://img.shields.io/badge/release-v1.25.4%20%28schema%2031%29-0b6bcb)
![License](https://img.shields.io/badge/license-MIT-115e59)
![Python](https://img.shields.io/badge/python-%3E%3D3.10%20%7C%20zero--C--compile-1f7a4c)
![Backend](https://img.shields.io/badge/solver-0.0--ULP%20NumPy%20%2B%20pure--Python-5a4fcf)
![Security](https://img.shields.io/badge/security-zero--pickle%20.npz%20%7C%20strict--CSP%20%7C%20RO%20wheel-8a4b08)

> **The Finite-AGO2 Empirical Paradox**: When an exogenous miRNA mimic is transfected into human cells, post-transfection intracellular small-RNA sequencing reveals that the exogenous guide can account for **`80.83%`** (`GSE196460` HEK293T `miR-1` raw small-RNA) of cellular small-RNA reads—substantially displacing endogenous guides (`let-7`, `miR-21`, etc.) from finite AGO2 and **indirectly derepressing transcripts that carry zero binding sites (`TargetScan = 0.0`) for the transfected miRNA** (while *in vitro* affinity-purified recombinant AGO2–miRNA RBNS preparations such as `GSE140214` reach `97.73%–99.55%` single-guide saturation as an extreme biochemical boundary). Open-system sequence predictors assign `0.0` to every such gene and emit identical static scores across every cell lineage.

**MiRAGE (`v1.25.4`, state schema `31`, canonical preset `paper_benchmark_v1_25_4`)** is a **Closed-System Intracellular AGO2 Competition-Field Simulator & Causal Perturbation Compiler**. Rather than stacking disconnected black-box heuristics, MiRAGE derives **five emergent non-linear biological phenomena**—(1) `TargetScan = 0.0` AGO2-eviction indirect derepression, (2) precursor-mass-conserving `5'`-isomiR seed rewiring, (3) Frisch–Waugh–Lovell collinear-family shadow demotion, (4) CVaR mimic dose phase-transition sweet-spots & survival-space APA sign flips, and (5) exact $2^3 = 8$ Shapley cell-context response inversion (`0.53 s` across `13,305` genes via 2-snapshot solver compilation)—from a **single governing convex grand-canonical chemical-potential Hamiltonian** ($\Phi(\mathbf{u})$, 7-nt hard-core AGO2 steric clash + 8–35 nt TNRC6 Boltzmann transfer matrix) and compiles predictions directly into falsifiable `H840A` Prime Editing `epegRNA` (`Addgene #174038` complete 3-insert / 6-oligo `/5Phos/` BsaI Golden Gate kit + `eBlocks` U6 cassette, *in silico* circularization-verified) / `psiCHECK-2` 4-arm rescue experiments (`mirage design-ext03`). It packages an immutable-DB zero-pickle biophysical sidecar (`data/sidecars/mirage_biophysical_atlas_v1_25_4.npz`, `248,108 bytes`, `0` perturbation RNA-seq training labels: row-stochastic 3'UTR Markov sponge `S1`, cell-line cytoplasmic `pM` molarity `S2`, **unsupervised $\ln K_D$-orthogonal Tandem-APA closed-loop & boundary-distance $d_{\mathrm{bound}} = \min(d_{\mathrm{stop}}, d_{\mathrm{polyA}})$ post-binding efficacy `S3`**, `166` literature SLAM-seq / `21,106`-gene provenanced basal half-lives `S4`, `261`-TF / `1,688`-edge signed CollecTRI/DoRothEA-A human TF regulons `S5`, `79` seed-verified canonical Ensembl GRCh38 3'UTRs with `967` precomputed `310.15 K` Turner/McCaskill MRE opening energies, and `60/60` sequence-derived Ensembl GRCh38 full-3'UTR AU fractions for HeLa AGO2-RIP reference genes).

---

## Figure 1 — Closed-System Biophysical Architecture & Wet-Lab Loop

```mermaid
flowchart LR
  subgraph P1["A. Stage-1 Finite-AGO2 Loading"]
    S1A["Small-RNA Supply (TruSeq R^0.72 / 4N-UMI AQ-seq R^1.0 / Empirical AGO2-IP)"]
    S1B["5'-nt MID Bias + Apo-AGO2 Turnover (tau = 2.5)"]
    S1A --> S1B
  end

  subgraph P2["B. 1D Boltzmann Transfer-Matrix & Coupled Steady-State"]
    S2A["7-nt Steric Clash + 8-35 nt TNRC6 Cooperativity (ln Z, theta_r, Cov, P_adj)"]
    S2B["Unified S1+CDS Decoy Sink + KD-Orthogonal Physical-Decay S3 Efficacy"]
    S2C["Coupled Guide-mRNA Steady-State (M_B = M_A * S_B / S_A)"]
    S2A --> S2C
    S2B --> S2C
  end

  subgraph P3["C. 3-Quantity Derepression & Causal Deconvolution"]
    S3A["Net Effect (calibrated_log2_fold_change)"]
    S3B["Physical Eviction (calibrated_ago2_eviction_log2fc) + Headroom-Gated eta"]
    S3C["5 Counterfactual Channels + Exact 2^3=8 Shapley Cell-State Rewiring"]
    S3D["Pivotal Freedman-Lane WLS Reverse MiRAGE + D6 Contrast Disambiguation"]
  end

  subgraph P4["D. 10-Minute Wet-Lab Closed Loop (EXT-03)"]
    S4A["Survival-Space APA Critical DeltaCt* Witness RT-qPCR"]
    S4B["Strand-Exact H840A Prime Editing epegRNA + psiCHECK-2 4-Arm Rescue"]
    S4C["IDT Bulk Order TSVs + Multi-Donor NLME LODO Calibration & Preregistration"]
  end

  S1B --> S2A
  S1B --> S2B
  S2C --> S3A
  S2C --> S3B
  S2C --> S3C
  S2C --> S3D
  S3A --> S4B
  S3B --> S4A
  S3D --> S4C
```

---

## Why MiRAGE? — 7-Axis Capability Matrix vs. Existing Tools

| Capability Axis | Static TargetScan 8.0 | McGeary 2019 Biochemical | Sylamer / `limma::camera` | `miRBooking` (Weill 2015 C CLI) | **MiRAGE `v1.25.4`** |
|---|---|---|---|---|---|
| **1. Finite-AGO2 Loading Competition & Indirect Derepression** | No (`0.0` on non-targets) | No (fixed free guide) | No | Partial (no Stage-1 loading saturation or apo-AGO2 turnover) | **Yes** (Stage-1 $5'$-nt MID bias + $R^{0.72}$ / `AQ-seq` $R^{1.0}$ + apo-AGO2 $\tau = 2.5$) |
| **2. 7-nt Steric Exclusion + 8–35 nt TNRC6 Boltzmann Cooperativity** | Heuristic distance term | Independent site sum | No | Independent site mass action | **Yes** (exact 1D Boltzmann transfer matrix inside $\ln Z$, $\theta_r$, $\mathrm{Cov}(I_a, I_b)$, and $P_{\text{adj}}(a \to b)$) |
| **3. Isoform / Tandem APA / ALE Uncertainty Bounds** | Fixed reference AIR | Single UTR | No | Equal/fixed transcript table | **Yes** (certified joint `(UTR, affinity, TF)` outer intervals + APA critical $\Delta C_t^*$ witness qPCR) |
| **4. Precursor-Conserving 5'-isomiR Seed Rewiring & ZSWIM8 TDMD** | Canonical families only | Custom 12-mer $K_D$ | K-mer words only | Static guide IDs | **Yes** ($\pm 1\text{–}3\text{ nt}$ hairpin mass conservation + $g_2$-mismatch `3prime_comp` + TDMD triggers) |
| **5. Multi-Family Collinear Reverse Driver Deconvolution** | N/A | N/A | Marginal per-word / per-set | N/A | **Yes** (`[1, cov_e]` FWL Moore–Penrose WLS + $k \ge 3$ eigen-subspace grouping + `D6` disambiguation) |
| **6. Multi-Donor NLME Dose Calibration & 4-Arm CRISPR Mediation** | N/A | N/A | N/A | N/A | **Yes** (Gauss–Hermite log-$\mathrm{EC}_{50}$ BLUP, LODO CV, strand-exact `H840A` `epegRNA` + 6-oligo `/5Phos/` Golden Gate IDT kit) |
| **7. Interactive Web Workbench + Python `AnnData` SDK + CLI** | Web / static TSVs | Code scripts | R / CLI | C/Meson/GLib CLI | **Yes** (strict-CSP 3-tab Web UI + `MirageEngine` `AnnData` SDK + `mirage` CLI) |

---

## Three Signature Capabilities Sequence-Only Tools Cannot Perform

### 1. `TargetScan = 0.0` Indirect Derepression & The 3-Quantity Derepression Contract
When exogenous mimics displace endogenous guides from AGO2, non-target transcripts (`MRE_pert = 0`) experience upward derepression while low-affinity direct targets can experience **antagonistic tug-of-war cancellation** between weak direct binding and strong endogenous eviction. Across all **28 acute perturbations** evaluated strictly on zero-site non-target genes (`MRE_pert = 0`, [`v1_25_4_ablation_table.md`](data/validation/v1_25_4_ablation_table.md)):

| Model (Strictly Non-Target Genes `MRE_pert = 0`) | Zero-Site Up ROC-AUC | Zero-Site Up AP | Zero-Site Up Hits@20 | Physiological `+0.25 log2FC` Precision |
|---|---:|---:|---:|---:|
| Static TargetScan 8.0 (`0.0` structural blind spot) | 0.5000 | 0.0207 | 0.41 | NA (`0.00` cands) |
| MiRAGE `loading_competition_only` (`L2` — Recommended Top-20 Up Screener) | 0.6389 | **0.0482** | **1.93** | **0.4444** |
| MiRAGE `v1.25.4` Physical Eviction Head (`calibrated_ago2_eviction_log2fc`) | **0.6403** | 0.0457 | 1.54 | **0.4444** |

MiRAGE `v1.25.4` reports three dimensionally consistent physical quantities on every gene and organizes the Web Workbench into a **4-Quadrant Tug-of-War Phase Portrait** (with a dimensionally pure Open-vs-Closed `Δlog₂FC` waterfall and separate dimensionless Static TargetScan WCS badge) and **3-Tab Candidate Triage Table** (`直接抑制 ↓` | `TargetScan=0 純粋ハイジャック上昇 ↑` | `綱引き相殺 & 既飽和/APAトラップ`):
- **Net Transcriptome Shift (`calibrated_log2_fold_change`)**: Primary unified fold-change scale across all charts, CSVs, and calibration slopes.
- **Physical AGO2 Eviction Amplitude (`calibrated_ago2_eviction_log2fc`)**: Exact upward derepression driven by endogenous guide displacement (`calibrated_other_mirnas_log2fc + calibrated_sibling_family_log2fc`), used to rank pure hijack candidates without small-denominator noise.
- **Headroom-Gated Fractional Derepression ($\eta_g^{\text{hijack}}$) & Tug-of-War Flag**: Reports fractional eviction relative to `baseline_repression_headroom_log2fc` (with regularized knee `0.15`, displaying the $\eta$ gauge strictly when headroom $\ge 0.25\ \mathrm{log_2FC}$) and flags `antagonistic_direct_vs_eviction_cancellation` whenever direct repression ($\le -0.08$) and endogenous eviction ($\ge +0.10$) oppose each other on the same transcript.

### 2. Cell-Context Paradox & Exact $2^3 = 8$ Shapley Competition Rewiring
Why does the same miRNA repress a target in one lineage or single-cell cluster yet appear inert or derepressive in another? MiRAGE evaluates all $2^3 = 8$ counterfactual worlds swapping **(1) focal guide supply**, **(2) target mRNA abundance**, and **(3) background competitor/sponge landscape** between Cell State A and Cell State B in memory with zero temporary directories (`MirageEngine.compare_cell_states`, CLI `mirage diff-rewire`, and Web UI 1-click **`POST /api/options/diff-rewire`** with inline CSP-safe Shapley SVG).

### 3. 10-Minute Computational-to-Wet-Lab Closed Loop (`EXT-03` IDT Order Kit)
From any perturbation or `mirage closed-loop-demo`, MiRAGE generates copy-paste-ready wet-lab execution artifacts (`mirage design-ext03`, `mirage protocol-card`):
- **`idt_dna_bulk_order.tsv`, `idt_eblocks_u6_epegRNA.tsv`, & `idt_rna_mimic_duplexes.tsv`**: Complete 3-insert (6-oligo) BsaI Golden Gate annealed oligo sets for `pU6-tevopreQ1-GG-acceptor` (`Addgene #174038`: `<=60 nt` `25nm STD` spacer & 3'-extension pairs + `/5Phos/` `82-nt` `100nm` F+E sgRNA scaffold pair, *in silico* circularization-verified with `0` internal/junction `BsaI`/`BsmBI` collisions, `GN19 > GN20 > gN20` U6 initiation ranking, `pegLIT` 8-nt linkers, `SpCas9`/`SpG` PAM shields) + dsDNA `eBlocks` U6 `epegRNA` expression cassettes, `psiCHECK-2` WT/Mut/zero-collision Arm-4 rescue duplexes, survival-space APA critical $\Delta C_t^*$ witness RT-qPCR primers, and `D6` collinear-family disambiguation primers.
- **`stage1_pilot_blank.tsv`, `powerAudit`, & Fail-Closed Preregistration**: Closed-form Minimum Detectable Effect Size (`MDES`) donor power audit (enforcing $\ge 3$ independent biological donors before single-concentration `nM` dosing) plus SHA-256 preregistration and evaluation (`mirage preregister-ext03` / `mirage evaluate-ext03`).

---

## 60-Second Quickstart (Doctor, Demo, Web UI, Python SDK, & CLI)

```bash
# 1. Verify environment, initialize synthetic demo DB, and run 10-second closed-loop showcase
python3 -m mirage_core doctor
python3 -m mirage_core init-db --db data/demo_reference.sqlite --reset --with-demo-data
python3 -m mirage_core closed-loop-demo --out-dir /tmp/mirage_demo_kit

# 2. Launch strict-CSP Web Workbench (http://127.0.0.1:8080)
python3 -m mirage_core serve --db data/demo_reference.sqlite --host 127.0.0.1 --port 8080

# 3. Quick 6-pillar verification benchmark & protocol card
python3 -m mirage_core info --db data/reference.sqlite
python3 -m mirage_core benchmark --quick --db data/reference.sqlite
python3 -m mirage_core protocol-card --db data/reference.sqlite --mirna hsa-miR-155-5p --effect mimic_35pct --out protocol.md
```

```python
# 4. Python SDK (`mirage_core` — dicts, TSVs, or single-pass CSR/CSC/COO scanpy/AnnData)
from mirage_core import MirageEngine

engine = MirageEngine("data/reference.sqlite")
base = engine.fit_baseline(
    mirna_counts={"hsa-let-7a-5p": 2400, "hsa-miR-155-5p": 40},
    baseline_tpm={"HMGA2": 180.0, "SOCS1": 220.0, "GAPDH": 999600.0},
    tissue="liver",
    condition="normal",
)
pert = engine.predict_perturbation(base["jobId"], mirna="hsa-miR-155-5p", effect="mimic_35pct")
print(pert["wetlabProtocolCard"]["markdownProtocol"])
```

---

## Unified `v1.25.4` Empirical Validation & Reproducibility Architecture

MiRAGE `v1.25.4` enforces a strict **Blind Holdout Firewall**, **Universal Core-Module Cryptographic `codeFilesSha256` Provenance Gate**, and **Dual-Denominator Readiness Gate** across three frozen public-GEO validation suites (`EXT-01`, `EXT-02`, `EXT-04`) and one prospective physical wet-lab trial gate (`EXT-03`), verified via independent dual-process replays (`data/validation/v1_25_4_replay_digests.json`) and `python3 scripts/evaluate_goal_criteria.py` (see [`DESIGN_DECISIONS_v1_25_4.md`](DESIGN_DECISIONS_v1_25_4.md)).

### 1. `EXT-01` — 58 Deposited GEO Libraries, 28 Batch-Matched Acute Contrasts & Out-of-Fold Audits
[`data/validation/v1_25_4_library_benchmark.json`](data/validation/v1_25_4_library_benchmark.json) and [`data/validation/v1_25_4_ablation_table.md`](data/validation/v1_25_4_ablation_table.md) evaluate 28 human miRNA transfections across 58 individual author-deposited libraries (`GSE140217` 34 HeLa libraries across 5 batches; `GSE140218` 24 HEK293FT libraries across 3 batches) using strict within-batch Leave-One-Condition-Out shared controls:

| Layer (`v1.25.4` Engine, $N = 28$ Contrasts) | Up ROC-AUC | Up AP | Up Hits@20 | Down Hits@20 | Down `>=1.5x` Cands | Calib Slope |
|---|---:|---:|---:|---:|---:|---:|
| `L0_Static_TargetScan` (`TargetScan`) | 0.5088 | 0.0207 | 0.41 | 9.91 | NA | NA |
| `L1_AGO2_Calibrated_Linear` (`Endogenous_Calibrated_Linear_TS`) | 0.6390 | 0.0420 | 1.50 | 9.76 | NA | NA |
| `L2_Loading_Competition_Only` (`loading_competition_only` — Top-20 Up Screener) | 0.6416 | 0.0473 | 1.96 | 9.94 | 10.89 | 1.1846 |
| `L3_Hamiltonian_Base_Raw` (7-nt clash + 8–35 nt Boltzmann) | 0.6428 | **0.0478** | **2.04** | 9.33 | 1.50 | 1.4895 |
| **`L7_Full_Canonical_v1_25_4`** (`continuous_langmuir_v1_25_4`, Tandem-APA closed-loop + `d_bound` `S3`) | 0.6415 | 0.0450 | 1.54 | **10.12** | 16.04 | **0.9822** |
| *Historical `v1.25.3`* (`continuous_langmuir_v1_25_3`, pure `d_bound` `S3`) | 0.6421 | 0.0455 | 1.54 | 9.87 | 15.14 | 0.9922 |
| *Historical `v1.25.2`* (`continuous_langmuir_v1_25_2`, geometric-mean `d_bound` `S3`) | 0.6415 | 0.0450 | 1.54 | 10.12 | 16.00 | 0.9819 |
| *Historical `v1.25.1`* (`continuous_langmuir_v1_25_1`, full-`L_UTR` decay `S3`) | 0.6414 | 0.0447 | 1.43 | 10.19 | 16.75 | 0.9703 |
| *Historical `v1.25.0`* (`continuous_langmuir_v1_25_0`, bivariate flat-UTR `S3`) | **0.6433** | 0.0462 | 1.68 | 9.73 | 13.50 | 1.0044 |
| *Historical `v1.24.1`* (`continuous_langmuir_v1_24_1`, 13-nt clash, 1D `S3`) | 0.6419 | 0.0451 | 1.43 | 10.08 | **17.21** | 0.9590 |

- **Unsupervised $\ln K_D$-Orthogonal Tandem-APA Closed-Loop & Boundary-Distance `S3` & Two-Stage Biophysical Audit (`D-03`)**: `S3` evaluates both closed-loop effective length $\overline{\ln L}_{\mathrm{APA}}$ and dynamic boundary proximity $\overline{\ln d}_{\mathrm{APA}}$ across retaining Tandem-APA isoforms (`Spearman(eff, ln K_D) = +0.00423 < 0.005`, `Spearman(eff, ln d_bound) = -0.4303`, `0` perturbation RNA-seq labels), restoring direct-repression Pareto superiority over static `TargetScan` (`Down Hits@20 = 10.12 > 9.91`) with calibration slope **`0.9822`**. Stage-A verifies 5-nt and 7-nt steric clash co-occupancy `== 0.0`, 18-nt TNRC6 cooperativity gain `+0.1028`, and HeLa AGO2-RIP partial Spearman **`+0.2572`** controlling `log2(TPM+1)` and **`60/60` sequence-derived Ensembl GRCh38 full-3'UTR AU fractions** (`0` constant-`0.55` imputations, `SD = 0.1079` across the `24` expressed RIP genes, up from `+0.1941` with TPM control alone); Stage-B evaluates FWL occupancy-conditioned post-binding residuals across the **`8` strictly disjoint experimental batches** (`5 HeLa + 3 HEK293FT`: **`8/8` positive batch means**, grand mean **`+0.0341`**, exact $2^8 = 256$ batch-block sign-flip two-sided **`p = 0.0078125`**, delete-1-batch block-jackknife $t_7$ 95% CI **`[+0.0249, +0.0432]`**, explicitly qualified as exploratory).
- **Symmetric Label-Free Simplex-Closure Out-of-Fold Calibration Audit (`D-05`)**: Applies baseline-TPM simplex closure $\widehat{\Delta}_{\mathrm{simplex},k}(\gamma_d, \gamma_i)$ symmetrically across training and held-out test folds (`0` test-fold labels), yielding 28-fold `LOPO` out-of-fold calibration slope **`0.9332`** (mean fitted indirect gain **`1.2026`**, resolving the asymmetric `0.8001` lower-bound pinning artifact) and 2-fold `HeLa <-> HEK293FT LOCO` cross-cell-line slope **`0.9595`**, while transparently auditing within-batch `LOO-mimic` shared-eviction attenuation relative to `Mock`-controlled perturbations.

```bash
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out first.json
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with first.json \
  --out data/validation/v1_25_4_library_benchmark.json --ablation-md-out data/validation/v1_25_4_ablation_table.md
```

### 2. `EXT-02` — Strictly Blind External Mock-Controlled Holdout (`GSE52530` & `GSE197483`)
[`data/validation/v1_25_4_external_protocol.json`](data/validation/v1_25_4_external_protocol.json), [`data/validation/v1_25_4_external_mock_validation.json`](data/validation/v1_25_4_external_mock_validation.json), and [`data/validation/v1_25_4_external_study_table.md`](data/validation/v1_25_4_external_study_table.md) lock four out-of-study mock-controlled contrasts (`GSE52530` HeLa `miR-124` & `miR-155` vs pUC19 Mock; `GSE197483` HEK293T `miR-1` & `miR-124` vs reagent Mock + untreated `GSE196460` small-RNA) strictly under blind `mimic_35pct` exposure:

| External Holdout Study | `loading_competition_only` Extra Up / Down Hits@20 vs Calibrated Linear | Canonical `v1.25.4` Extra Up / Down Hits@20 vs Calibrated Linear | Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted) Extra Up / Down Hits@20 |
|---|---:|---:|---:|
| `GSE52530` (HeLa, shared pUC19 Mock, 2+2 reps) | **+1.50** / +1.00 | **+0.00** / **+0.50** (`-1.00` up in legacy `v1.22` uncal CL) | -0.50 / +0.00 |
| `GSE197483` (HEK293T, shared reagent Mock, 2+2 reps) | **+1.00** / -1.00 | **+0.50** / **-0.50** (`-2.50` down in legacy `v1.22` uncal CL) | +0.00 / -2.00 |

`v1_25_4_external_study_table.md` reports full continuous `AP_down` / `AP_up` across all evaluated genes, `L2`–`L9` & LOLO drop-one sensitivity, descriptive 9-pattern arm-bootstrap ranges, and non-strippable `officialExecuted: bool` provenance for the upstream C/Meson/GLib `major-lab/mirbooking` (*Weill et al., NAR 2015*) CLI (`docker/Dockerfile.mirbooking_lock`, `scripts/run_official_mirbooking_cli.py`; strictly labeled `Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted)` whenever `officialExecuted = False`).

```bash
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out external-first.json
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with external-first.json \
  --out data/validation/v1_25_4_external_mock_validation.json --table-out data/validation/v1_25_4_external_study_table.md
```

### 3. `EXT-04` — Purified RBNS Prep 18M Spike-In QC Stress Test, Intracellular Post-Tfx Small-RNA, 4N-UMI `AQ-seq`, & Zero-Demeaned 346-Allocation Reverse Null
[`data/validation/v1_25_4_modality_and_chronic_benchmark.json`](data/validation/v1_25_4_modality_and_chronic_benchmark.json) and [`data/validation/v1_25_4_modality_table.md`](data/validation/v1_25_4_modality_table.md) validate orthogonal modalities strictly outside the blind `EXT-02` table:
- **Arm A.1 (`D-01`: `GSE140214` Purified Recombinant AGO2–miRNA RBNS Prep 18M Spike-In Quarantine QC & `>97%` Stress Test)**: Strictly separates McGeary et al. (*Science* 2019) recombinant HEK293T lysate *in vitro* RBNS preparations (`supportsIntracellularHeLaLoadingClaim = False`) from intracellular HeLa `AGO2-IP`, verifying `99.996%–99.998%` biological read mapping after quarantining `15.60M–17.96M` synthetic size-marker/spike-in reads and evaluating `99.55%` / `97.73%` asymptotic single-guide replacement sensitivity.
- **Arm A.2 (Intracellular Post-Transfection Total Small-RNA Oracle on `GSE196460` / `GSE197483` HEK293T)**: Smooth background-regularized `310.15 K` Turner/McCaskill mature-guide capture $P_{\text{eff}}(s_m) = 0.015 + 0.985 P_{\text{open}}(s_m)$ + `5'`-nt MID saturable loading resolves fixed-adapter ligation distortion (`80.83%` raw `miR-1` vs `3.47%` raw `miR-124`) while reporting `exposureIdentifiabilityTier = "indirect_total_small_rna_vesicle_confounded"` and vesicular unloaded-duplex sensitivity intervals (`Thomson et al., NAR 2013`).
- **Arm B (4N-UMI `AQ-seq` vs Ligation `TruSeq` Fidelity)**: Across `783` shared HeLa mature guides (`log10` abundance Spearman = **`0.7925`**) and `16` HeLa acute contrasts, `GSE310325` 4N-UMI `AQ-seq` under `5nt_linear` ($R^{1.0}$) closely matches `GSE303781` TruSeq ($R^{0.72}$).
- **Arm C (`D-02`: Chronic `MIR125B1` CRISPR KO, Honest Un-Demeaned 4-Clone Audit, & Zero-Demeaned 346-Allocation Independent-Library Empirical FPR)**: On `GSE259373`/`GSE259374` `MIR125B1` single-locus KO, sister-arm integer counts isolate `MIR125B1` (`Mann-Whitney AUC = 0.5377`, `regimeBanner = secondary_transcriptional_remodeling_dominant`), and the `4` true KO clones (`A12, A13, A17, A22` $\times$ `2` passages) are audited **without demeaning or pseudo-donors** ($\binom{4}{2} = 6$ `2v2` clone splits, `permAlpha005Attainable = False`, `0/6` false positives, `min q = 0.6607`). Empirical familywise FPR at `BH-FDR q <= 0.05` is calibrated across **all $\sum_{k=0}^4 \binom{4}{k}^3 = 346$ zero-demeaned condition-and-batch-balanced `12v12` splits** of unmodified `GSE140218` (`24` independent biological libraries across `3` experimental batches, `df = 20`) through multi-replicate `run_option_reverse_mirage` with empirical Wu-Smyth `camera_vif`, achieving **`0 / 346` (`0.0%`) familywise false positives (`min q = 0.7007`)**.

```bash
python3 scripts/replay_modality_and_chronic.py --db "$DB" --bench-dir "$BENCH" --ext-dir "$LIBRARIES" --out ext04-first.json
python3 scripts/replay_modality_and_chronic.py --db "$DB" --bench-dir "$BENCH" --ext-dir "$LIBRARIES" --compare-with ext04-first.json \
  --out data/validation/v1_25_4_modality_and_chronic_benchmark.json --md-out data/validation/v1_25_4_modality_table.md
```

### 4. Task-Specific Model Roles & Dual-Denominator Readiness Ledger
- **Acute Indirect Derepression Top-20 Discovery (`loading_competition_only`, GUI preset `upregulation_top20_loading_only`, & `calibrated_ago2_eviction_log2fc` Eviction Head)**: Recommended primary hypothesis generator when selecting Top-20 transcripts derepressed via finite-AGO2 eviction (`Up Hits@20 = 1.96` on `EXT-01`; `+1.50` and `+1.00` extra Up Hits@20 on `EXT-02`). Under `35%` exogenous mimic loading ($\tau = 2.5, f_{\mathrm{eff}} = 0.85$), shared apo-AGO2 stabilization bounds global endogenous eviction to `27.2%` (`~ +0.10 to +0.35 log2FC`, physically below a `1.5x` `+0.585 log2FC` threshold).
- **Full Coupled Biophysical Reference, Direct Repression, Amplitude Calibration & Counterfactual Design (`continuous_langmuir`, unified canonical default preset `paper_benchmark_v1_25_4`)**: Recommended for direct-repression ranking (`Down Hits@20 = 10.12 > TargetScan 9.91` on `EXT-01`; `50.0` total `Down Hits@20` across `EXT-02`), calibrated transcriptome fold-change prediction (`Calib Slope = 0.9822`), 5-channel counterfactual attribution, sub-second $2^3 = 8$ Shapley cell-state rewiring (`0.53 s`), and `EXT-03` prospective assay design (uniform ranking superiority over `loading_competition_only` on upward `Hits@20` is intentionally **not** claimed).
- **Non-Goalpost-Moving Dual-Denominator Gate**: `python3 scripts/evaluate_goal_criteria.py` reports **`COMPUTATIONAL_&_PUBLIC_GEO_READINESS`** (`EXT-01` + `EXT-02` + `EXT-04` + all mathematical, biophysical, security, packaging, and dual-backend software gates) separately from **`PROSPECTIVE_WETLAB_TRIAL_GATE (EXT-03)`**, which remains `0 / 1 (AWAITING_PHYSICAL_BENCH_EXECUTION)` until physical multi-donor wet-lab measurements registered prior to data collection are supplied.
- **Full Revision History**: See [`CHANGELOG.md`](CHANGELOG.md), [`REVISION_ARCHIVE.md`](REVISION_ARCHIVE.md), and [`RELEASE_NOTES.md`](RELEASE_NOTES.md).

---

## Repository Layout

- `pyproject.toml`, `_mirage_build_backend.py`, & `mirage_core/`: installable 39-module acyclic Python SDK (`MirageEngine`, single-pass CSR/CSC/COO `AnnData` aggregator, $2^3 = 8$ Shapley `compare_cell_states`, compiler-free CSR `mmap` site store, zero-pickle `.npz` sidecar atlas, tail-`sys.meta_path` `.pth` legacy `server` compatibility shim with `SOURCE_DATE_EPOCH` deterministic wheel builds) and `mirage` CLI (`doctor`, `init-db`, `closed-loop-demo`, `audit-geo-intake`, `info`, `analyze`, `perturb`, `reverse`, `isomir`, `dose-response`, `mediation`, `stoichiometry`, `protocol-card`, `design-ext03`, `preregister-ext03`, `evaluate-ext03`, `diff-rewire`, `benchmark --quick`, `serve`)
- `public/`: strict-CSP Web Workbench (`index.html`, `styles.css`, `app.js`) with 4-quadrant Tug-of-War phase portrait, 3-tab candidate triage, 5 counterfactual channels, `D6` qPCR disambiguation card, and 1-click Shapley cell-context rewiring
- `server/app.py` & `server/analysis.py`: read-only `site-packages`-safe bounded HTTP server (`Host`/`Origin`/`Sec-Fetch-Site`/`Content-Type` DNS-rebinding & CSRF guards) and legacy compatibility entrypoints
- `sql/schema.sql`, `scripts/init_db.py`, `scripts/fetch_reference_data.py`, `scripts/import_hpa_expression.py`, `scripts/build_reference_db.py`, `scripts/build_biophysical_sidecar.py`: reference SQLite schema/builders and unsupervised static `.npz` sidecar builder
- `scripts/replay_geo_libraries.py`, `scripts/replay_external_hela.py`, `scripts/replay_modality_and_chronic.py`, `scripts/run_official_mirbooking_cli.py`, `scripts/run_benchmark_evaluation.py`, `scripts/generate_counterexample_verification.py`, `scripts/evaluate_goal_criteria.py`: deterministic dual-process public-GEO replay runners, upstream C `mirbooking` CLI runner, dual-backend counterexample generator (`data/validation/counterexample_verification_v1_25_4.json`), and universal-provenance-verified Dual-Denominator Readiness evaluator
- `METHOD_DESIGN.md`, `DESIGN_DECISIONS_v1_25_4.md`, `THIRD_PARTY_DATA.md`, `DEPLOYMENT_LEGAL_CHECKLIST.md`, `PUBLICATION_GUIDE_JA.md`, `SERVER_CONFIG.md`, `CITATION.cff`: mathematical methods, 4-researcher trade-off consensus specification, third-party data governance, public service legal checklist, Japanese publication checklist, and citation metadata (`v1.25.4`)

---

## Production Reference DB & Local Web Server

```bash
# Build local data/reference.sqlite from official TargetScanHuman 8.0, MirGeneDB, and Human Protein Atlas URLs
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms

# Verify an existing reference DB without rebuilding
python3 scripts/fetch_reference_data.py --db data/reference.sqlite --verify-only

# Launch local Web Workbench behind localhost (or behind Nginx for protected deployments)
MIRAGE_DB=/path/to/reference.sqlite \
MIRAGE_RESULTS=/path/to/results \
python3 server/app.py --host 127.0.0.1 --port 8080
```

### HTTP Endpoints Exposed by `server/app.py`
- `GET /`: strict-CSP Web Workbench UI
- `GET /api/config`: tissue list, seed-family metadata, canonical presets (`paper_benchmark_v1_25_4`), and DB status
- `POST /api/stage-baseline-rna`: streaming upload for custom Control RNA-seq (`Gene Symbol, TPM` CSV/TSV/gz)
- `POST /api/analyze` & `POST /api/analyze-upload`: miRNA table (`ngs`, `aqseq`, `microarray`) or streaming FASTA/FASTQ/gzip/ZIP submission
- `POST /api/options/mirna-perturbation` (alias `/api/options/mirna-amplification`): fold, exogenous mimic pool share (`5%`–`50%`), downregulation, or 3-stage experimental modality (`crispr_ko`, `crispr_all_loci_ko`, `cluster_ko`/`cluster_oe`, `antagomir_degradation`, `lentiviral_oe`, `lna_antagomir`, `tough_decoy`, or empirical `postPerturbationAgo2Ip`)
- `POST /api/options/diff-rewire`: zero-tempdir $2^3 = 8$ Shapley single-cell / cross-context competition rewiring with inline `shapleySvg`
- `POST /api/options/dose-response`: 5-point exogenous mimic sweep (`5%`–`50%`), emergent CVaR specificity sweet-spot $S_\lambda(c)$, and multi-donor Gauss–Hermite NLME LODO calibration
- `POST /api/options/reverse-mirage`: pivotal Freedman–Lane WLS full-rank Frisch–Waugh–Lovell multi-family driver inference with `D6` contrast disambiguation
- `POST /api/options/isomir`: precursor-mass-conserving $\pm 1\text{–}3\text{ nt}$ 5' cleavage isomiR seed-rewiring analysis
- `POST /api/options/stoichiometry-sensitivity`: fixed-ratio discretization convergence & stoichiometry ratio $\rho$ sweep
- `POST /api/options/mediation-verification`: HC2/Bell–McCaffrey/Fieller 4-arm CRISPR/reporter mediation verification
- `GET /api/results/{job_id}/{file}.csv`: result CSV downloads (`data_a.csv`, `match_pairs.csv`, `normalized_mirna.csv`, `matching_diagnostics.csv`, `data_attribution.csv`, and per-`optionRunId` perturbation `changed_1_5x.csv`, `changed_2_0x.csv`, `data_b.csv`)

### Input Formats, Privacy Boundary, & Matching Modes
- **Accepted small-RNA inputs**: two-column CSV/TSV (`expression`, `count`, `counts`, `reads`, `rpm`, `tpm`, `signal`, `intensity`, or `AQ-seq` UMI counts) and read-sequence `.fa`/`.fasta`/`.fastq`/`.gz`/`.zip` files (mapped deterministically to human miRBase IDs in TargetScanHuman 8.0, with MirGeneDB alias/sequence compatibility and paralog locus stem-arm normalization). Browser uploads stream to temporary files (default `8 GiB` limit via `MIRAGE_MAX_UPLOAD_BYTES`) and are deleted in a `finally` block. Non-demo runs require explicit data-authorization acknowledgement; `data/demo/HCT116_miRNA.fastq` and `MIRAGE_ALLOW_SERVER_PATH=1` remain disabled unless explicitly opted in by a local operator. See [`DEPLOYMENT_LEGAL_CHECKLIST.md`](DEPLOYMENT_LEGAL_CHECKLIST.md).
- **Preparation vs. Out-of-Sample Evaluation**: Baseline preparation computes multiplicative gene-wise `correction_R = T0_tpm / matched_tpm_1` so **Data A** reconstructs baseline TPM by calibration identity; scientific accuracy is evaluated strictly out-of-sample on perturbed **Data B** using held-fixed `correction_R`, distinguishing DB-unindexed families (`db_unindexed_family`) from unexpressed target sets (`predicted_targets_unexpressed`).
- **Continuous Equilibrium & Discrete `stable_da`**: Default presets solve continuous mass-action / 1D Boltzmann equilibrium (`continuous_langmuir` under unified canonical default `paper_benchmark_v1_25_4`, `loading_competition_only`, `target_depletion_only`), while `matchingMode = "stable_da"` (`presetProfile = "legacy_discrete_stable_da"`) provides exact 1-by-1 dynamic molecule-ranked Gale–Shapley Deferred Acceptance (Gale & Shapley 1962; Hatfield & Milgrom 2005) and `"greedy"` provides a one-pass comparator.

---

## Standalone Clean-Environment Reproduction (`v1.25.4`)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run full unit & scientific regression suite in both NumPy and pure-Python modes
python3 -m unittest discover -s tests -v
python3 -c "import sys, unittest; sys.modules['numpy'] = None; res = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover('tests')); raise SystemExit(0 if res.wasSuccessful() else 1)"

# 2. Build bit-deterministic offline PEP 517 wheel (bundles .npz sidecar, SQL schema, Web UI, & tail .pth server shim)
SOURCE_DATE_EPOCH=1735689600 python3 -m pip wheel --no-deps --no-build-isolation -w dist .

# 3. Regenerate dual-backend counterexample verification manifest & run Dual-Denominator Readiness Gate
python3 scripts/generate_counterexample_verification.py
python3 scripts/evaluate_goal_criteria.py
```

When tagging a Git release (keeping third-party downloads and `data/reference.sqlite` excluded via `.gitignore`):

```bash
git add pyproject.toml _mirage_build_backend.py MANIFEST.in mirage_core/ server/ public/ scripts/ sql/ tests/ docker/ \
  data/tissues.tsv data/demo_mirna_input.csv data/README.md data/sidecars/ data/validation/ \
  README.md METHOD_DESIGN.md DESIGN_DECISIONS_v1_25_4.md CHANGELOG.md REVISION_ARCHIVE.md RELEASE_NOTES.md \
  CITATION.cff PUBLICATION_GUIDE_JA.md THIRD_PARTY_DATA.md DEPLOYMENT_LEGAL_CHECKLIST.md SERVER_CONFIG.md \
  LICENSE requirements.txt .gitignore .gitattributes
git commit -m "Release MiRAGE v1.25.4"
git tag -a v1.25.4 -m "MiRAGE v1.25.4"
```

---

## Attribution, Citation, & License

- **Third-Party Data Attribution**: MiRAGE uses TargetScanHuman 8.0 miRNA–target predictions, MirGeneDB mature sequence aliases, and Human Protein Atlas tissue RNA expression acquired locally at database-build time from official provider URLs (never bundled with the MIT source and never queried via live external APIs during user analysis; raw context++ scores are not exported in result CSVs). Follow all provider citation and licensing terms in [`THIRD_PARTY_DATA.md`](THIRD_PARTY_DATA.md).
- **Software Citation**: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.25.4) [Computer software]. GitHub repository: https://github.com/tos-gene/MiRAGE (see [`CITATION.cff`](CITATION.cff))
- **License**: MiRAGE source code is released under the [MIT License](LICENSE). Third-party datasets and user inputs/outputs remain subject to their respective providers' or owners' terms.
