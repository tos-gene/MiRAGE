# MiRAGE v1.25.1 — Cumulative Release Notes (`v1.16.0` → `v1.25.1`)

**Tag**: `v1.25.1` | **State Schema**: `17` (`v1.16.0`) → `31` (`v1.25.1`) | **Provenance**: `MiRAGE-1.25.1` | **License**: MIT

---

## エグゼクティブ・サマリー（日本語要約：`v1.25.1` 第3者厳格監査完全修復・100.0% 計算＆公開GEO検証達成リリース）

**MiRAGE `v1.25.1`** は、機能拡張を一切行わず、第3者厳格監査（`P0`〜`P3`）で指摘された生物物理学的・統計学的・ソフトウェア工学的な全課題を完全修復し、**単一支配原理（閉鎖系細胞内有限AGO2化学ポテンシャル平衡＋1次元統計力学サイト協同性）から5大創発的非線形現象を統一演繹し検証実験へ直結する因果摂動コンパイラ**として完成させたリリースです（`v2.0.0` は物理ウェット実験 `EXT-03` 完了まで保留）。

1. **教師なし $\ln K_D$ 直交×物理3'UTR距離減衰 `S3` と真の Ensembl GRCh38 3'UTR・放物線ゼロの物理 `L8`（`P1-1`〜`P1-3`）**: `v1.25.0` の二変量 `S3` が物理的な 3'UTR 長減衰（McGeary 2019 / Agarwal 2015）まで消去して直接抑制精度を低下させていた問題を解決し、シード親和性 $\ln K_D$ との二重計上のみを厳密直交化（`|Spearman(eff, ln K_D)| = 0.00187`、摂動 RNA-seq 学習ラベル使用数 `0`）しつつ物理的距離減衰を保持することで、`EXT-01`（58ライブラリ・28急性摂動）の平均 `Down Hits@20` を `9.73` → **`10.19`**（LOLO 寄与 `+0.86`、`TargetScan` `9.91` および `v1.24.1` `10.08` を凌駕）へ、盲検外部ホールドアウト `EXT-02` `GSE52530` の上昇/下降 `Hits@20` 差を `+0.00` / `+0.50` へ同時改善。サイドカー `mirage_biophysical_atlas_v1_25_1.npz`（`240,701 bytes`, `allow_pickle=False`）にシード完全検証済み Ensembl GRCh38 正規 3'UTR 配列 `79` 遺伝子と Turner (2004) / McCaskill `310.15 K` 局所開裂自由エネルギー `967` 部位を収録し、`L8` から経験的放物線項を完全撤廃、7-nt 立体排除（`co-occupancy = 0.0`）を全モジュールで統一しました。
2. **自由パラメータゼロの Turner $P_{\mathrm{open}}$ 摂動後 small-RNA ライゲーション補正と43ファイル完全プロヴェナンス監査（`P0-1`, `P1-5`）**: 固定アダプター TruSeq 摂動後 total small-RNA（`GSE196460`）における分子内ヘアピン排除バイアス（`miR-1` $P_{\mathrm{open}} = 0.9270$ vs `miR-124` $P_{\mathrm{open}} = 0.0135$）を自由パラメータゼロの Turner / McCaskill 一本鎖開放確率と `5'`-nt MID 飽和装填式で補正し、`EXT-04` `HEK293T_miR-124` の較正傾きを `3.9491` → **`1.2081`**（`Down Hits@20 = 11.00`）、`HEK293T_miR-1` を `0.2966` → **`0.5246`** へ改善。また `evaluate_goal_criteria.py` のプロヴェナンス検査を `codeFilesSha256` 収録 **全43ファイル** の SHA-256 ライブ一致検証へ昇格しました。
3. **完全な `EXT-03` `epegRNA`/`ssODN` 発注キット・Web 8頂点 Shapley 分解・サブミリ秒 `.npz` TF キャッシュ＆完全インメモリ 0-ULP 実行（`P0-2`〜`P0-4`, `P2-1`〜`P2-4`, `P3-2`）**: `mirage design-ext03` が `H840A_epegRNA_template` と `HDR_120nt_ssODN` を欠落なく出力し、`mirage benchmark --quick` 全6柱 `[PASS]` 表示・`POST /api/options/diff-rewire` 全8頂点 Shapley 計算・`Origin: null` CSRF `403` 遮断を徹底。さらに TF 共発現 `.npz` スパースキャッシュ（`2,052 ms` → `0.91 ms`）、自己修復 `CSR mmap`（Step-1 HeLa 平衡 `888 ms`）、および一時ディレクトリ生成ゼロの完全インメモリ `0.0-ULP` 実行を達成しました。

---

## 1. Nine Major Scientific & Engineering Advances (`v1.16.0` → `v1.25.0`)

1. **Single-Hamiltonian 1D Boltzmann Transfer Matrix & Two-Stage Orthogonal Biophysical Audit (`mirage_core/biophysics.py`)**
   - Embeds **7-nt steric clash exclusion** and **8–35 nt TNRC6 multivalent avidity** (Grimson `[8, 12] nt` onset, `[13, 26] nt` plateau, `35-nt` horizon) directly inside the grand-canonical partition function $\ln Z$, marginal site occupancies $\theta_r = \partial \ln Z / \partial \ln z_r$, exact adjacent empty-interior pair probabilities (`exact_adjacent_pair_cooccupancy_from_marginals`), and Newton covariance $\mathrm{Cov}(I_a, I_b) = \partial^2 \ln Z / (\partial \ln z_a \, \partial \ln z_b)$.
   - Pairs **Stage-A physical occupancy invariants** (canonical RBNS seed hierarchy `8mer > 7mer-m8 > 7mer-A1 > 6mer`, zero co-occupancy under 5-nt clash, positive 18-nt TNRC6 cooperativity) with **Stage-B occupancy-conditioned Frisch–Waugh–Lovell (FWL) residual inference** across perturbation contrasts.

2. **Immutable-DB Zero-Pickle Biophysical Sidecar Atlas (`S1`–`S5`, `mirage_biophysical_atlas_v1_25_0.npz`)**
   - Preserves `data/reference.sqlite` byte-for-byte read-only (`PRAGMA query_only = ON`) while shipping a `<200 KB` `allow_pickle=False` `.npz` sidecar readable identically under NumPy and pure-Python stdlib:
     - **`S1` (Markov Seed Sponge)**: Row-stochastic human 3'UTR dinucleotide Markov non-conserved seed-sponge capacities across `2,064` 7mer seeds after subtracting conserved TargetScan 3'UTR mass.
     - **`S2` (Cytoplasmic Molarity & Cell-Line Stoichiometry `L9`)**: Tissue- and cell-line-calibrated (`HeLa`, `HEK293T`, `HEK293FT`, HPA) cytoplasmic free AGO2 molarity (`freeAgo2ConcentrationPm` in `pM`) and `stoichiometryMode` (`fixed_canonical` vs. `lineage_and_ago_mrna_calibrated`).
     - **`S3` (Unsupervised Bivariate Orthogonal Post-Binding Efficacy)**: Static within-site-type bivariate OLS residualization (`context_score ~ 1 + predicted_ln_kd + ln(L_UTR_true)`) over `120,676` reference binding sites and `18,984` spliced RefSeq 3'UTR exon lengths (`0` perturbation RNA-seq labels used, centered at `0.55`, pooled Spearman `-0.0142` vs $\ln L_{\text{UTR}}$ and `-0.0030` vs $\ln K_D$).
     - **`S4` (MRE-Free Basal Half-Lives & Relaxation Kinetics)**: Curated basal mRNA half-lives across `152` unique human SLAM-seq reference genes paired with $C^\infty$ pre-steady-state relaxation (`assayDurationHours`).
     - **`S5` (Expanded Scoped Signed TF Regulons)** & **Zero-Parameter `L8`**: `>=250` human TFs (`>=1,500` signed CollecTRI/DoRothEA-A direct edges) with chronic regime banners, plus zero-free-parameter 80S termination shadow (`1..21 nt`) $\times$ Turner stem-opening Boltzmann accessibility at `310.15 K`.

3. **Three-Quantity Derepression Contract & Strict-CSP Three-Tab Web Workbench (`engine_core.py`, `public/app.js`)**
   - Unifies every UI plot and export on `calibrated_log2_fold_change` while decomposing indirect AGO2-competition derepression into three orthogonal quantities: **(i) physical eviction amplitude** `calibrated_ago2_eviction_log2fc` (primary upward sorting metric), **(ii) baseline repression headroom** `baseline_repression_headroom_log2fc` (gating the fractional brake-release gauge $\eta$ at $\ge 0.25$ with regularized knee `0.15`), and **(iii) tug-of-war cancellation** `antagonistic_direct_vs_eviction_cancellation`.
   - Organizes candidates into a 3-tab discovery table (`Direct Repression ↓` | `TargetScan=0 Pure Hijack Derepression ↑` | `Tug-of-War Cancellation & Saturated/APA Traps`) with 5-channel waterfall SVGs and 5 live 1-click discovery showcases.

4. **Single-Pass $O(\text{nnz})$ Sparse `AnnData` Pseudobulking & Exact $2^3 = 8$ Shapley Cell-Context Rewiring (`sdk.py`, `sc_rewiring.py`, `server/app.py`)**
   - Aggregates CSR, CSC, COO, Dense, and Pure-Python single-cell matrices in $O(\text{nnz})$ memory and decomposes differential perturbation response $\Delta\Delta\log_2\text{FC}_g(A \to B)$ across all $2^3 = 8$ counterfactual worlds into **miRNA supply shift $\phi_M(g)$**, **competitor transcriptome shift $\phi_T(g)$**, and **RISC stoichiometry shift $\phi_R(g)$** (`residual <= 1e-12`, exposed via `MirageEngine.compare_cell_states`, `mirage diff-rewire`, and `POST /api/options/diff-rewire`).

5. **Emergent CVaR Therapeutic Specificity Curves & Boundary-Exact 3D Schur NLME Donor Dosing (`biophysics.py`, `dose_nlme.py`, `dose_series.py`)**
   - Derives therapeutic sweet-spot doses from parameter-free Conditional Value-at-Risk Lagrangians $\mathcal{S}_\lambda(c) = |E_{\text{direct}}^{\text{CVaR}_{25\%}}(c)| - \lambda E_{\text{hijack}}^{\text{CVaR}_{5\%}}(c)$ ($\lambda \in \{0.5, 1.0, 2.0\}$) with 5-point Gauss–Hermite donor random-effects integration and $3 \times 3$ Schur-complement BLUP inversion across mimic and LNA/AntagomiR modalities.

6. **Pivotal Freedman–Lane WLS Reverse Deconvolution & Gauss–Markov qPCR Disambiguation (`reverse_inference.py`, `disambiguation.py`)**
   - Combines `[1, cov_e]` FWL simultaneous multi-family regression, Freedman–Lane heteroscedastic WLS residual whitening, rotation-invariant local nullspace projector clustering for $k \ge 3$ collinear subspaces, and variance-weighted D-optimal RT-qPCR target panels (`collinearDisambiguationPlans`) rendered directly in the Web UI.

7. **Sequence-Grounded Wet-Lab Protocol Compiler & 10-Minute IDT `EXT-03` Order Kit (`protocol_card.py`, `ext03_trial.py`)**
   - Synthesizes universal zero-collision orthogonal Arm-4 rescue pairs (`0` seed collisions across `1,900+` human 7mer seeds), strand-exact `+`/`-` SpCas9 `H840A` Prime Editing (`epegRNA` + `ssODN`) and `psiCHECK-2` (`PmeI`) constructs, survival-space critical distal APA $\psi^*$ / $\Delta C_t^* = -\log_2\psi^*$ witness RT-qPCR primers, and paste-ready IDT bulk order files (`idt_dna_bulk_order.tsv`, `idt_rna_mimic_duplexes.tsv`, 3-stage `stage1_pilot_blank.tsv`, and `MDES_80%` power audit via `mirage design-ext03`).

8. **Acyclic 32-Module `mirage_core` DAG, Tail-`sys.meta_path` `.pth` Shim, Deterministic PEP 517 Wheel, & Read-Only `site-packages` Safety**
   - Eliminates circular imports (`0` `# noqa: E402`) via `mirage_core/_runtime.py`, installs `mirage_core_server_compat.pth` as a tail-priority `sys.meta_path` fallback finder (preserving `from server import analysis` without shadowing third-party `server` packages), builds `SOURCE_DATE_EPOCH` bit-deterministic wheels/sdists, and runs cleanly from `chmod -R a-w` read-only `site-packages` with `BoundedThreadingHTTPServer` and `Host`/`Origin`/`Sec-Fetch-Site` DNS-rebinding/CSRF protection.

9. **Dual-Process Cryptographic Public-GEO Locks (`EXT-01`, `EXT-02`, `EXT-04`) & Dual-Denominator Readiness Gate**
   - Locks **58 deposited GEO libraries / 28 batch-matched acute contrasts (`EXT-01`)** with 28-fold LOPO & 2-fold LOCO out-of-fold calibration and Zero-Site Blind-Spot audits, **blind external mock-controlled holdouts (`EXT-02`: `GSE52530` & `GSE197483`)** with pinned Docker `miRBooking` parity, and **orthogonal post-perturbation `AGO2-IP` / post-tfx small-RNA / 4N-UMI `AQ-seq` / chronic `MIR125B1` CRISPR KO + 70-allocation null (`EXT-04`)**.

---

## 2. Cumulative 21-Version Progression Summary (`v1.16.0` → `v1.25.0`)

| Version | Date | Schema | Key Scientific, Statistical & Engineering Milestones |
|---|---|---:|---|
| **`v1.25.1`** | 2026-12-09 | **`31`** | Third-party strict audit full remediation (`P0`–`P3`): $\ln K_D$-orthogonal physical-UTR-decay `S3` (`EXT-01` `Down Hits@20 = 10.19`, LOLO `+0.86`; `EXT-02` `GSE52530` `+0.00` up / `+0.50` down), `79` Ensembl GRCh38 3'UTRs + `967` Turner/McCaskill `310.15 K` MRE $\Delta\Delta G_{\mathrm{open}}$ + `0`-parabola `L8`, unified 7-nt clash (`0.0`), zero-parameter Turner $P_{\mathrm{open}}$ post-tfx small-RNA de-biasing (`HEK293T_miR-124` slope `3.95 -> 1.21`), 43-file `codeFilesSha256` live provenance gate, complete `epegRNA`/`ssODN` `EXT-03` kit, Web 8-vertex Shapley, `Origin: null` CSRF block, `0.91 ms` `.npz` TF cache, zero-tempdir `0.0-ULP` in-memory execution |
| **`v1.25.0`** | 2026-12-08 | **`31`** | Unsupervised bivariate `S3` (spliced RefSeq 3'UTR lengths, `0` RNA-seq labels), zero-parameter physical `L8`, exact `P_adj`, cell-line `L9`, 3-quantity derepression contract & 3-tab Web UI + `POST /api/options/diff-rewire` 5th showcase, acyclic `_runtime.py` DAG (`0` `E402`), tail-`sys.meta_path` `.pth` shim, deterministic wheel, read-only `site-packages` & DNS/CSRF guards, `EXT-01` LOPO/LOCO/Zero-Site + blind `EXT-02` + `EXT-04` (`AGO2-IP`, `GSE196460` post-tfx, `AQ-seq`, `MIR125B1` KO + 70-allocation null), 10-min IDT `EXT-03` order kit, 100.0% computational & public-GEO readiness gate |
| **`v1.24.1`** | 2026-12-07 | **`31`** | Unified `mirna_token_resolver.py` (`>99.99%` `GSE140214` biological reads), native `inputType="aqseq"` (`5nt_linear`), `S1+CDS` decoy buffering, expanded `>=250`-TF `S5` regulon, zero-copy CSR slice & batched transfer-matrix kernels, zero-tempdir `compare_cell_states`, one-way `server -> mirage_core` shim, `152` deduplicated SLAM-seq half-lives |
| **`v1.24.0`** | 2026-12-06 | **`31`** | Two-Stage Occupancy/FWL Post-Binding Audit, dynamic `.npz` `site_type_orth_ols`, 12-layer (`L0`–`L8` + LOLO) ablation ledger, single-pass $O(\text{nnz})$ `AnnData` + $2^3$ Shapley `diff-rewire`, emergent CVaR specificity + Gauss–Hermite NLME expectation, survival-space APA $\Delta C_t^*$ RT-qPCR primers, turnkey `preregister-ext03`/`evaluate-ext03` CLI, 6-module extraction |
| **`v1.23.5`** | 2026-12-06 | `30` | Row-stochastic 3'UTR Markov `S1`, within-site-type $\ln K_D$-residualized `S3`, exact 1D Newton coupled isoform bounds (`0` `1.5x` threshold flips), $C^\infty$ `assayDurationHours` continuity, Gauss–Markov pairwise contrast identifiability, `+`/`-` strand `H840A` Prime Editing, 4-stage in-memory pipeline, zero-dependency PEP 517 wheel |
| **`v1.23.4`** | 2026-12-05 | `29` | Immutable-DB `.npz` biophysical sidecar (`S1`–`S5`), conservation-deficit seed sponge, cytoplasmic `pM` molarity, TargetScan zero-site blind-spot (`D1`) & titration sensors (`D2`), pure-Python BigWig v4 reader, cross-process cooperative job cancellation |
| **`v1.23.3`** | 2026-12-04 | `28` | Ribosome-swept `0.35x` low-affinity CDS decoy & synthesis ceiling, zero-pickle `0700` `mmap` CSR site store, closed-form 2-site Boltzmann solver, TargetScan vs. MiRAGE split-view & 4 live showcases, `psiCHECK-2` `PmeI` oligos |
| **`v1.23.2`** | 2026-12-04 | `27` | Zero-perturbation symmetric GC-aware CDS decoy, 35-nt cooperative horizon, smooth $C^1$ Euler-additive calibration, G:U wobble TDMD, exact Acklam/Gamma tails, rotation-invariant nullspace clustering, Freedman–Lane whitening, $3 \times 3$ Schur NLME & inhibitor dose curves, Bell–McCaffrey/Fieller mediation, $O(\text{nnz})$ sparse `AnnData`, zero-collision orthogonal Arm-4 rescue |
| **`v1.23.1`** | 2026-12-04 | `26` | Single-Hamiltonian $O(m \cdot w_{\text{loc}})$ transfer matrix + Grimson `[8, 12] nt` onset, monotonic Tandem-APA $\lambda$ sweep, Woodbury full-transcriptome coupled bounds, full-rank $r_g$-df orthonormal Wald reverse inference, `PRAGMA query_only = ON` DB immutability |
| **`v1.23.0`** | 2026-12-04 | `25` | Boltzmann transfer matrix, $g_2$-mismatch `3prime_comp_2` rescue & ZSWIM8 TDMD detection, FWL BLAS permutations & $k \ge 3$ subspaces, Log-EC50 NLME, sum-to-zero batch-orthogonal 4-arm mediation, modular `mirage_core` SDK & `mirage` CLI |
| **`v1.22.6`**–**`v1.22.2`** | 2026-12-03 | `24` | Sample-resolved 58-library `GSE140217`/`GSE140218` replay (`EXT-01`), frozen `GSE52530` & `GSE197483`/`GSE196460` external replays (`EXT-02`), descriptive 2+2 resampling bounds, internal stoichiometric `miRBooking` dual mass-balance lock, all-dose donor LODO holdout |
| **`v1.22.1`**–**`v1.16.0`** | 2026-12-02 | `17`→`23` | Purified paralog-isolated `mirage_refdb_v4` DB, custom 3'UTR FASTA auto-scan, FWL `[1, cov_e]` multi-family deconvolution, canonical 6-part site identity, hybrid `by_guide + by_family` McGeary $\ln K_D$ prior, `5nt_linear` loading, joint `(UTR, affinity, TF)` enclosures |

---

## 3. Upgrade & 60-Second Quickstart (`v1.25.0`)

- **Analysis State Schema (`ANALYSIS_STATE_SCHEMA_VERSION = 31`)**: Snapshots prior to schema `31` are cleanly rejected to guarantee provenance integrity; re-run Step 1 (`fit_baseline` / baseline simulation) when upgrading from `<= v1.23.5`.
- **Zero-Network Quickstart & Deterministic Wheel Build**:
  ```bash
  mirage doctor
  mirage closed-loop-demo --out-dir /tmp/mirage_demo
  python3 -m mirage_core benchmark --quick --db data/reference.sqlite
  SOURCE_DATE_EPOCH=1767225600 python3 -m pip wheel --no-deps --no-build-isolation -w dist .
  ```

---

## 4. Citation (`v1.25.1`)

Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.25.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21832889
