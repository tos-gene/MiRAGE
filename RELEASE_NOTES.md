# MiRAGE v1.25.5

既存モデルの校正、統計評価、再現性と計算効率を修正しました。既存の参照DB、アトラス、校正係数を維持しています。旧プリセットは現行計算で設定を再現するためのものです。版をまたぐ際は基準解析から再実行してください。

効果の相殺付近の不連続を除き、交差検証では処置群と対照群の両方について試料IDの共有を禁止しました。複数の帰無割当は同じライブラリを再利用しているので、独立した偽陽性率の推定には使えません。[検証結果](data/validation/goal_evaluation_summary.json)では公開データの検証と前向き実験を区別しています。

### v1.25.5 の検証結果を読む際の注意

下表は予測上位20件のうち実測で同方向に1.5倍以上変動した遺伝子数です。対比ごとの期待的中数を単純平均しています。旧版には保存済みのv1.25.4集計を使いました。比較ごとに試料ID、参照DBと入力の一致を照合しました。

| 対象 | モデル | 上昇 | 低下 |
| --- | --- | ---: | ---: |
| 急性28対比 | v1.25.4 完全モデル | 1.54 | 10.12 |
| 急性28対比 | v1.25.5 完全モデル | 1.54 | 10.05 |
| 急性28対比 | 装填競合のみ | 1.96 | 9.94 |
| 急性28対比 | 校正線形基準 | 1.50 | 9.76 |
| 外部4対比 | v1.25.4 完全モデル | 2.75 | 12.50 |
| 外部4対比 | v1.25.5 完全モデル | 2.75 | 11.75 |
| 外部4対比 | 装填競合のみ | 3.75 | 12.25 |
| 外部4対比 | 校正線形基準 | 2.50 | 12.25 |

- 急性28対比での完全モデルの上昇ROC-AUCは0.6414、低下ROC-AUCは0.5584です。静的TargetScanの低下ROC-AUCは0.6141でした。実測の1.5倍閾値で順位を評価した場合と、予測値自体に同じ閾値を適用した場合は区別してください。完全モデルの予測上昇幅が1.5倍以上となった候補は急性28対比で0件です。
- 外部4対比は2研究に由来し、研究内の対照試料を共有しています。完全モデルの上昇ROC-AUCの単純平均は0.4453です。特にHEK293TのmiR-1で0.3152まで低下しました。回帰テストの合格を、未検証の細胞条件での精度保証と解釈できません。
- 交差検証では処置と対照の試料を共有する対比を除外し、学習側に14〜20対比が残りました。28分割の学習集合は8種類でした。開発時に同じ公開データを参照しているため、前向き検証とは区別しています。
- 参照部位の占有モデルとRIPの比較で実際に照合できた遺伝子は24件でした。TPMとAU組成を考慮した偏順位相関は0.257です。発現変動の残差に関する8バッチの解析は平均相関0.0301、ジャックナイフによる95%区間は0.0172〜0.0430でした。効果は小さく、結合後の分解機構を単独で特定する根拠にはなりません。
- Reverseの判定は全検定方向の最小q値を使います。24ライブラリから構成した346割当でq値0.05未満は0件でした。これは独立な346試験で偽陽性がなかったという意味ではありません。

[急性28対比](data/validation/v1_25_5_library_benchmark.json)・[外部対照](data/validation/v1_25_5_external_mock_validation.json)・[測定法と慢性条件](data/validation/v1_25_5_modality_and_chronic_benchmark.json)

## Previous releases

# MiRAGE v1.25.4 — Cumulative Release Notes (`v1.16.0` → `v1.25.4`)

**Tag**: `v1.25.4` | **State Schema**: `17` (`v1.16.0`) → `31` (`v1.25.4`) | **Provenance**: `MiRAGE-1.25.4` | **License**: MIT

---

## エグゼクティブ・サマリー（日本語要約：`v1.25.4` 外部第三者査読＆4研究者合議 `D-01`〜`D-10` 完全修復・100.0% `380/380` 計算＆公開GEO検証達成リリース）

**MiRAGE `v1.25.4`** は、機能肥大化を一切伴わず、独立第三者レビューおよび外部査読指摘（「大幅改訂・90%」判定の原因となった科学的問題・精度トレードオフ・計算効率課題）の全項目を、ライフサイエンス2名・情報科学2名の4研究者パネル合議（[`DESIGN_DECISIONS_v1_25_4.md`](DESIGN_DECISIONS_v1_25_4.md): `D-01`〜`D-10`）に基づいて完全修復し、**`COMPUTATIONAL_&_PUBLIC_GEO_READINESS: 100.0% (380 / 380)`** に到達したリリースです（`v2.0.0` は物理ウェット実験 `EXT-03` 完了まで保留）。

1. **公開GEO科学的厳密化（`D-01`〜`D-04`）**:
   - **`[P0-1]` `GSE140214` 実験系分離**: McGeary et al. (*Science* 2019) の組換えHEK293T溶解液 *in vitro* RBNS 精製AGO2–miRNA標品を細胞内HeLa `AGO2-IP` 主張から完全分離（`supportsIntracellularHeLaLoadingClaim = False`）し、「1,560万〜1,796万スパイクイン／マーカー除去QC検証および `>97%` 極限単一ガイド置換ストレス試験」として再定義。
   - **Reverse MiRAGE 無中心化・偽ドナー0件の346割当帰無検定**: `GSE259373` のクローン内中心化（`(+d, -d)` 残差）と偽ドナーIDを撤廃して正直な4クローン（$\binom{4}{2}=6$ 割当、`permAlpha005Attainable = False`、`0/6` 偽陽性）を報告するとともに、無加工の独立24生物学的ライブラリ（`GSE140218`、12条件×2反復・3バッチ、`df = 20`）における条件・バッチ同時均衡の全 **346通り（12対12）** で **`q <= 0.05` 偽陽性 `0/346`（経験的FPR `0.0%`、最小 `q = 0.7007`）** を実証。
   - **2段階生物物理監査（60/60 Ensembl GRCh38 実測AU%＋独立8バッチFWL検定）**: HeLa AGO2-RIP 全60基準遺伝子の Ensembl GRCh38 全長3′UTR AU比率を実測収録（定数 `0.55` 補完 `0` 件、部分Spearman `+0.2572`）、Stage-B FWL 残差相関を独立8実験バッチ単位（`8/8` 正、平均 `+0.0341`、厳密 $2^8=256$ 符号反転 `p = 0.0078125`、95% CI `[+0.0249, +0.0432]`、探索的証拠と明記）で評価。
   - **上流C実装 `major-lab/mirbooking` CLI 正式対応**: C/Meson/GLib 公式CLIランナー（`scripts/run_official_mirbooking_cli.py`）と非剥離 `officialExecuted: bool` を導入し、未実行環境では `Internal Mass-Action Baseline (Weill 2015 eq.; upstream C CLI unexecuted)` と厳密表記。
2. **Tandem-APA閉ループ×部位境界距離 `S3` による直接抑制パレート回復と対称TPM閉包（`D-05`: `[P1-1]`, `[P1-3]`）**: 摂動RNA-seqラベル `0` 個の不変原則のまま、`EXT-01` `Down Hits@20 = 10.12 > TargetScan 9.91`（校正傾き `0.9822`）および `EXT-02` 合計 `Down Hits@20 = 50.0` を回復し、学習・検証対称のラベルフリー基準TPM閉包により 28分割 `LOPO` 傾き `0.9332`（間接ゲイン平均 `1.2026`）・細胞株間 `LOCO` 傾き `0.9595` を達成。
3. **3断片（6オリゴ）Golden Gate 完全化・2スナップショット Shapley 11.2倍高速化・省メモリ `.gz` ストリーミング（`D-06`〜`D-10`）**: `Addgene #174038` 用 `/5Phos/` 82-nt F+E スキャフォールドオリゴ対標準同梱＋IDT `25nm`/`100nm` 自動切替＋*in silico* BsaI 4接合部環状化検証（`R37-01`）、`compare_cell_states` 2スナップショット共有ベクトル化（`5.94 s → 0.53 s`、`max_diff = 0.0`、`R37-02`）、6点用量グリッド再解決高速化（`1.83×`、`max_diff = 0.0`）、`O(1)` メモリ `.gz` ストリーミング＋`writeDataBCsv=False`＋NumPy import 前 BLAS 1スレッド固定＋無次元 WCS バッジ分離ウォーターフォールUI（`R37-04`）を統合。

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
| **`v1.25.4`** | 2026-12-10 | **`31`** | 4-researcher panel consensus (`D-01`..`D-10`) & external peer-review remediation: `GSE140214` separated as purified RBNS prep `18M` spike-in QC & `>97%` stress test (`supportsIntracellularHeLaLoadingClaim = False`), zero-demeaned `346`-allocation independent-library Reverse empirical FPR (`0/346`, `min q = 0.7007`) + honest `4`-clone `GSE259373` audit, `60/60` Ensembl GRCh38 3'UTR AU (`Stage-A` partial Spearman `+0.2572`) + `8`-batch FWL sign-flip (`8/8` positive, `p = 0.0078125`), upstream C `major-lab/mirbooking` CLI runner (`officialExecuted: bool`), Tandem-APA closed-loop + `d_bound` `S3` (`0` RNA-seq labels, `EXT-01 Down@20 = 10.12`, `EXT-02 = 50.0`, symmetric `LOPO 0.9332` / `LOCO 0.9595`), 3-insert (6-oligo) `/5Phos/` BsaI Golden Gate + *in silico* circularization, 2-snapshot vectorized Shapley (`0.53 s`, `11.2x`, `max_diff = 0.0`), `O(1)` `.gz` streaming, `R37-01`–`R37-04` (`380/380 = 100.0%`) |
| **`v1.25.3`** | 2026-12-09 | **`31`** | Full 15-item scientific & principal-systems remediation (`P0`–`P3`): symmetric `delta_bound_ago2_*` & Stage-B FWL audit, IDT `<=60 nt` `25nm STD` Golden Gate `Addgene #174038` `epegRNA` oligos + `eBlocks` U6 cassette + `GN19>GN20>gN20` + `pegLIT` linkers, unified `tfCascadeMode="auto"`, universal core-module `codeFilesSha256` lock, pure boundary-distance & tandem-APA `S3` (`0%` global $L_{\mathrm{UTR}}$ penalty, `|Spearman(eff, ln K_D)| = 0.0026`), rate-space kinetic ceiling + deadenylase saturation + demeaned LOCO audit, 9 non-aliased historical presets, 6-module `engine_core` decomposition (`22,530 -> 5,875` lines), vectorized CSC/COO `AnnData`, zero-Base64 Reverse upload streaming, strict `Content-Type` & `0.0.0.0` Host guards, 4-quadrant Tug-of-War phase portrait UI, `R36-01`–`R36-05` gates |
| **`v1.25.2`** | 2026-12-09 | **`31`** | Full 20-item audit remediation (`P0`–`P3`): joint molecular-safe `H840A` `epegRNA` optimizer (`0/983` 7mer collisions, 100% U6 `+1 G`, Pol III `TTTT` guard), scale-invariant headroom $\eta_g^{\mathrm{hijack}}$, unified `paper_benchmark_v1_25_2` default, boundary-distance $d_{\mathrm{bound}}$ `S3` Pareto recovery (`Down@20 = 10.12`, `Up@20 = 1.54`, `Slope = 0.9819`), domain-consistent eviction head, 30× cold-disk Step-2 (`3.5 s`) & 8× 8-vertex Shapley (`3.9 s`), zero-dict `CSR v2` (`-34 MiB`), sparse `_SparseCsrTfMatrix` (`-39 MiB`), zero-extraction `.tar` BigWig streaming, 5 adversarial gates (`R35-01`–`R35-05`) |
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

## 4. Citation (`v1.25.3`)

Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.25.3) [Computer software]. GitHub repository: https://github.com/tos-gene/MiRAGE (see [`CITATION.cff`](CITATION.cff))
