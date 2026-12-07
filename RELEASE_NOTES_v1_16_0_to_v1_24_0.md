# MiRAGE v1.24.0 Cumulative Release Notes (`v1.16.0` → `v1.24.0`)

> **GitHub Release Title**: `MiRAGE v1.24.0 — Statistical-Mechanical AGO2 Competition Field, Biophysical Sidecar Atlas, Single-Cell Shapley Rewiring & Turnkey Causal Toolkit (Cumulative Update from v1.16.0)`
> **Tag**: `v1.24.0` | **State Schema**: `17` (`v1.16.0`) → `31` (`v1.24.0`) | **License**: MIT

---

## 日本語リリースノート（`v1.16.0` → `v1.24.0` 累積アップデート網羅版）

本リリースは、現在 GitHub (`origin/main`) で公開されていた **`MiRAGE v1.16.0`（状態スキーマ `17`）から最新版 `v1.24.0`（状態スキーマ `31`）までの全 19 バージョン分の科学的・統計的・システム工学的進化を一括統合した大型アップデート** です（前向きウェット検証コホート `EXT-03` 完了前のためメジャー番号は `v1.x` 系を維持しています）。

### 1. `v1.16.0` からの 8 大革新ハイライト

1. **単一ハミルトニアン 1D ボルツマン転送行列と二段階直交生物物理監査（`mirage_core/biophysics.py`）**
   - 従来の独立部位近似・事後補正を刷新し、7-nt 立体衝突排除と 8〜35 nt の距離依存 TNRC6 多価協同性を単一分配関数 $\ln Z$・周辺占有率 $\theta_r = \partial \ln Z / \partial \ln z_r$・厳密共分散 $\operatorname{Cov}(I_a, I_b)$ に統合。
   - **Stage-A（物理的占有率不変条件：RBNS シード階層・立体排除・協同性利得・長さ正規化 AGO2 密度）** と **Stage-B（Frisch–Waugh–Lovell 占有率条件付き結合後分解効率残差＋コントラスト単位クラスタ符号反転検定）** の二段階直交監査を確立。
2. **不変参照DBを維持するゼロPickle `.npz` 生物物理サイドカーアトラス（`S1`–`S5`, `mirage_core/atlas_sidecar.py`）**
   - `data/reference.sqlite` を 1 バイトも変更せず（`PRAGMA query_only = ON`）、Wheel 同梱可能な `mirage_biophysical_atlas_v1_24_0.npz`（NumPy・標準ライブラリ両対応）により以下を供給：
     - **`S1`**: 行確率正規化ヒト 3'UTR ジヌクレオチド Markov 非保存シードスポンジ容量（2,064 種 7mer）
     - **`S2`**: 組織・細胞容積別の細胞質遊離 AGO2 モル濃度（`pM`）および系統・AGO/mRNA 比較正（`stoichiometryMode`）
     - **`S3`**: シード種別内の生化学的 $\ln K_D$ 交絡を OLS 直交除去した結合後コンテキスト効率（`pure_context_orthogonal`、120,676 部位で $|r_S| \le 0.010$）
     - **`S4`**: MRE 二重計数を排した 150 ヒト遺伝子の実験階層付き基底 mRNA 半減期＋前定常状態緩和動力学（`assayDurationHours`）
     - **`S5`**: 汎組織 vs 系統特異的（`PMID` 来歴付き）符号付き転写因子（TF）レギュロン分離
3. **単一パス $O(\text{nnz})$ 疎行列 `AnnData` 集約と厳密 $2^3=8$ Shapley 細胞状態競合再配線（`mirage_core/sdk.py`, `sc_rewiring.py`）**
   - Scanpy / `AnnData`（CSR, CSC, COO, Dense, Pure-Python）を `.toarray()` 展開なしで単一パス集約し、Empirical Bayes により `AGO2/AGO1/TNRC6A` 化学量論を正則化。
   - 2つの細胞状態間の摂動応答変化 $\Delta\Delta\log_2\text{FC}_g(A \to B)$ を **miRNA 供給変化 $\phi_M$・標的トランスクリプトーム競合場変化 $\phi_T$・細胞内化学量論変化 $\phi_R$** へ $2^3=8$ 頂点で厳密分解（残差 $\le 10^{-12}$、`mirage diff-rewire`）。
4. **創発的 CVaR 治療特異性スイートスポット曲線 $\mathcal{S}_\lambda(c)$ と NLME ドナー個別化投与設計（`dose_nlme.py`, `dose_series.py`）**
   - 恣意的な閾値ペナルティを廃し、直接標的抑制利得 $|E_{\text{direct}}^{\text{CVaR}_{25\%}}(c)|$ と内在性 RISC ハイジャック毒性 $E_{\text{hijack}}^{\text{CVaR}_{5\%}}(c)$ の熱力学的曲率差から最適投与シェアを導出（Mimic・LNA/AntagomiR 両対応、5点 Gauss–Hermite ドナー変量効果積分、$3\times 3$ Schur 補行列 BLUP）。
5. **高次元共線性に対する FWL 同時逆推論・回転不変部分空間クラスタリング・Gauss–Markov 識別パネル設計（`reverse_inference.py`, `disambiguation.py`）**
   - Freedman–Lane 異分散 WLS 残差白色化、Acklam 正規逆関数＋厳密対数不完全ガンマ $\chi^2$ 上側確率、回転不変零空間射影レバレッジによる部分空間クラスタリング、および共線ファミリー群を最小実験で切り分ける分散重み付き D-最適 RT-qPCR パネル設計を実装。
6. **配列根拠に基づくウェット検証プロトコル・コンパイラ（`protocol_card.py`, `ext03_trial.py`）**
   - 全 1,900+ ヒト内在性 7mer シードとの衝突ゼロを保証する **直交 Arm-4 レスキューペア自動合成**、両鎖対応 SpCas9 `H840A` Prime Editing (`pegRNA` PBS/RTT) ＆ `psiCHECK-2` (`PmeI`) オリゴ設計、生存空間上の厳密な **臨界遠位 APA 比率 $\psi^*$ / $\Delta C_t^*$ 証人 RT-qPCR プライマー（SantaLucia 1998 + Owczarzy 2004 $T_m$ 整合）**、非心 $t$ 検出力設計、および暗号学的事前登録 CLI（`mirage preregister-ext03` / `evaluate-ext03`）を完備。
7. **26 モジュール `mirage_core` SDK / 14 サブコマンド `mirage` CLI / 4段階インメモリパイプライン / ゼロ依存 PEP 517 Wheel**
   - ディスク一時 CSV 不要の `solve_equilibrium -> estimate_effects -> classify_candidates -> export_files` パイプライン、`/tmp` Pickle RCE を根絶した `0700` 所有権 `mmap` CSR サイトストア、C コンパイラ不要の純 Python Kent BigWig v4 リーダー（`bigwig_pure.py`）、`setuptools` すら不要な標準ライブラリ PEP 517 ビルドバックエンド（`_mirage_build_backend.py`）を構築。
8. **厳密 CSP 準拠インタラクティブ Web ワークベンチ＆凍結外部ベンチマーク再現体系（`EXT-01` / `EXT-02`）**
   - インライン `style` ゼロの厳密 CSP 下で、4象限 TargetScan 乖離アトラス、双曲線位相図、5チャネル反事実ウォーターフォール、4群媒介フォレストプロット、4大非線形現象ワンクリックショーケース、非同期ジョブ協調キャンセル（`DELETE /api/jobs/<id>`）を実装。
   - 58 GEO ライブラリ（28 急性摂動：`L0`–`L8` 逐次＋LOLO アブレーション）および凍結外部モック制御研究（`GSE52530` HeLa / `GSE197483`+`GSE196460` HEK293T）の独立2プロセス SHA-256 完全一致リプレイロックを収録。

---

### 2. バージョン別・スキーマ進化一覧（`v1.16.0` → `v1.24.0` 全 19 リリース段階）

| バージョン | 日付 | スキーマ | 主な科学的・統計的・システム工学的到達点 |
|---|---|---:|---|
| **`v1.24.0`** | 2026-12-07 | **`31`** | 2段階占有/FWL結合後効率監査、動的 `.npz` 直交OLS、150遺伝子半減期、12層（`L0`–`L8`＋LOLO）アブレーション、単一パス `AnnData`＋$2^3$ Shapley細胞状態比較（`diff-rewire`）、創発的CVaR特異性＋Gauss–Hermite期待値、臨界APA $\Delta C_t^*$ qPCRプライマー設計、`preregister-ext03`/`evaluate-ext03` CLI、6ドメインモジュール分割（`analysis.py` `-53.2%`削減）、`<5s` `benchmark --quick` |
| **`v1.23.5`** | 2026-12-06 | **`30`** | 行確率正規化3'UTR Markov `S1`、種別内 $\ln K_D$ 直交化 `S3`、1D Newton結合アイソフォーム高速境界（閾値反転 `0`）、$C^\infty$ 時間連続性（`assayDurationHours`）、Gauss–Markov対比識別性、両鎖 `H840A` Prime Editing、4段階インメモリパイプライン、ゼロ依存PEP 517 Wheel |
| **`v1.23.4`** | 2026-12-05 | **`29`** | 不変DB用 `.npz` 生物物理サイドカー（`S1`–`S5`）、保存欠損補正シードスポンジ、細胞質 `pM` 濃度、TargetScanゼロ部位盲点サマリ（`D1`）・滴定センサ（`D2`）、純Python BigWig v4リーダー、プロセス間協調キャンセル |
| **`v1.23.3`** | 2026-12-04 | **`28`** | 80Sリボソーム掃引低親和CDSデコイ（`0.35x`）＆合成天井制限、ゼロPickle `mmap` CSRサイトストア（`0700`安全キャッシュ）、2部位閉形式Boltzmann解、TargetScan対MiRAGE並列スプリットビュー、`psiCHECK-2` `PmeI` オリゴ |
| **`v1.23.2`** | 2026-12-04 | **`27`** | ゼロ摂動対称GC依存CDSデコイ、35nt協同地平、滑らかな $C^1$ Euler分解較正、G:UゆらぎTDMD、Acklam/Gamma厳密確率変換、回転不変零空間クラスタリング、Freedman–Lane白色化、$3\times 3$ Schur NLME＆阻害剤曲線、Fieller媒介CI、$O(\text{nnz})$ 疎 `AnnData`、全ヒトシード衝突ゼロ直交Arm-4レスキュー |
| **`v1.23.1`** | 2026-12-04 | **`26`** | 単一ハミルトニアン $O(m\cdot w_{\text{loc}})$ 転送行列＋Grimson `[8,12] nt` 立ち上がり、単調Tandem-APA閾値掃引、Woodbury全トランスクリプトーム結合境界、正規直交基底 $r_g$-df Wald逆推論、`PRAGMA query_only=ON` 読取専用DB不変化 |
| **`v1.23.0`** | 2026-12-04 | **`25`** | 13nt立体排除＋8–35nt TNRC6 Boltzmann転送行列、`3prime_comp_2` $g_2$ミスマッチ保護＆ZSWIM8 TDMD検出、FWL単一GEMM順列＆$k\ge 3$ 固有部分空間、Log-EC50 NLME、和ゼロ制約バッチ直交4群媒介、`mirage_core` SDK/CLI創設 |
| **`v1.22.6`** | 2026-12-03 | `24` | 外部2+2再標本化の記述統計厳密化、内部 `miRBooking` 比較器の固定転写産物母集団＆二重質量保存検査、用量較正RNA推定量・遺伝子パネルSHA-256拘束 |
| **`v1.22.5`** | 2026-12-03 | `24` | 全培養・全用量を横断するドナー単位LODOホールドアウト、単一ドナー依存媒介フラグ、外部GEO研究の独立2プロセス決定論的リプレイ |
| **`v1.22.4`** | 2026-12-03 | `24` | 凍結外部研究（`GSE52530` HeLa / `GSE197483`+`GSE196460` HEK293T）のタイ考慮Top-20評価、競合背景（`TPM > 0`）と評価閾値（`TPM >= 1`）の分離 |
| **`v1.22.3`** | 2026-12-03 | `24` | 58個別GEOライブラリ（HeLa 34＋HEK293FT 24）のサンプル単位バッチ整合コントラストリプレイ＆`lsy-6` 陰性対照監査 |
| **`v1.22.2`** | 2026-12-02 | `24` | 順方向/逆方向AGO2装填則の対称化、ドナー＋バッチ射影ペア媒介対比、交換可能生物学的ユニット順列FDR、ネイティブ3'UTR補償部位監査 |
| **`v1.22.1`** | 2026-12-02 | `23` | DB＋FASTA統合後の物理部位マスキング一貫化、正則化前ランク＆Moore–Penrose条件付き逆推論、4軸媒介監査、滑らかな $C^\infty$ apo-AGO2代謝回転、3対象（既知/平均/新規ドナー）用量推奨分離 |
| **`v1.22.0`** | 2026-12-02 | `22` | パラログ分離参照DB純化＆$|cs|$重み付き `mean_isoform_ratio`、全エンドポイント3'UTR FASTA自動走査、未登録ガイド背景スポンジ（`0.35`）、仮想5'-isomiR＆ヘアピン質量保存、FWL `[1, cov_e]` 多ファミリー同時逆推論 |
| **`v1.20.0`** | 2026-12-01 | `21` | `-2/-3` 3'補償部位のガイド固有テーブル隔離＆McGeary $\ln K_D$ 事前分布、`5nt_linear` 装填モード、DNA結合TF厳選（非TF RBP除外）、多ファミリーリッジWLS、HTTP媒介検証エンドポイント |
| **`v1.19.0`** | 2026-11-30 | `20` | 連続エルミートTF駆動＆厳密4頂点外包区間、`by_guide + by_family` 座標別ハイブリッド部位解決、6要素部位ID＆5タプル `maskedSiteKeys`、ドナークラスタHC2ワイルドブートストラップ |
| **`v1.18.0`** | 2026-11-29 | `19` | 一次MRE境界（`primary_isoform_*`）とTF伝播総効果境界（`isoform_*`）の分離＆公開APIリプレイ証明、正規6要素部位キー、段階ペア用量較正と飽和時片側下限 |
| **`v1.17.0`** | 2026-11-28 | `18` | 同時 `(UTR, affinity)` 符号/1.5倍認定＆非結合モード遺伝子別厳密直積列挙、完全マージ `reproduciblePayloadOverrides`、3段階支持RNA濃度領域、SVDランク判定デザイン行列 |
| **`v1.16.0`** | 2026-11-27 | `17` | 以前のGitHub公開ベースライン（同時 `(site_affinity, utr_isoform_share)` 境界、ドナー＋バッチ同時識別性、化学量論TPM対組成頑健DE分離、3層媒介整合性分離） |

### 3. 互換性・移行に関する注意事項（Breaking / Schema Notes）
- **解析状態スキーマ（`ANALYSIS_STATE_SCHEMA_VERSION = 31`）**: `v1.16.0`（スキーマ `17`）以前に生成された `data/results/<jobId>/analysis_state.json` は安全のためクリーンに拒否されます。アップグレード後に Step 1（基本解析）を再実行してください。
- **参照データベース（`data/reference.sqlite`）**: パラログ分離された正規スキーマ（`mirage_refdb_v4`）を使用します。既存環境で古い DB をお使いの場合は `python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms`（または `init_db.py` ＋ `fetch_reference_data.py`）で再構築してください。第三者データ本体や生成済み SQLite DB は `.gitignore` によりリポジトリには同梱されません。

---

## English Release Notes (`v1.16.0` → `v1.24.0` Cumulative Upgrade)

This release delivers the complete 19-version scientific, statistical, biophysical, and principal-engineering evolution of **MiRAGE** from **`v1.16.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 17`)** to **`v1.24.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 31`)**.

### Major Highlights Since `v1.16.0`

1. **Single-Hamiltonian 1D Boltzmann Transfer Matrix & Two-Stage Orthogonal Biophysical Audit (`mirage_core/biophysics.py`)**: Embeds 7-nt steric clash exclusion and 8–35 nt TNRC6 avidity directly into the grand-canonical partition function $\ln Z$, marginal occupancies $\theta_r$, and Newton covariance $\operatorname{Cov}(I_a, I_b)$, backed by `Stage-A` thermodynamic occupancy invariants and `Stage-B` Frisch–Waugh–Lovell occupancy-conditioned post-binding residual inference (`clusterSignFlipTwoSidedPValue = 0.001465` across 28 acute contrasts).
2. **Wheel-Packaged Zero-Pickle Biophysical Sidecar Atlas (`mirage_biophysical_atlas_v1_24_0.npz`, `S1`–`S5`)**: Keeps `data/reference.sqlite` strictly read-only (`PRAGMA query_only = ON`) while supplying row-stochastic human 3'UTR dinucleotide Markov non-conserved seed-sponge capacities (`S1`), tissue-specific cytoplasmic `pM` molarity & lineage/AGO-mRNA stoichiometry (`S2`), dynamic `.npz` within-site-type $\ln K_D$-orthogonalized post-binding context efficacy (`S3`), 150-gene MRE-free tier-provenanced mRNA half-lives + $C^\infty$ pre-steady-state relaxation (`S4`), and pan-tissue vs. lineage-tagged signed TF regulons (`S5`).
3. **Single-Pass $O(\text{nnz})$ `AnnData` Pseudobulking & Exact $2^3=8$ Shapley Cell-State Competition Rewiring (`mirage_core/sdk.py`, `sc_rewiring.py`, `mirage diff-rewire`)**: Aggregates CSR/CSC/COO/Dense single-cell matrices in a single pass without dense `.toarray()` copies, regularizes `AGO2/AGO1/TNRC6A` stoichiometry via Empirical Bayes, and decomposes cell-state perturbation rewiring $\Delta\Delta\log_2\text{FC}_g(A \to B) = \phi_M(g) + \phi_T(g) + \phi_R(g)$ exactly across all 8 counterfactual corners.
4. **Emergent CVaR Specificity Sweet-Spot Curves & Boundary-Exact 3D Schur NLME Donor Dosing (`biophysics.py`, `dose_nlme.py`)**: Replaces heuristic hinge penalties with parameter-free CVaR Lagrangians $\mathcal{S}_\lambda(c) = |E_{\text{direct}}^{\text{CVaR}_{25\%}}(c)| - \lambda E_{\text{hijack}}^{\text{CVaR}_{5\%}}(c)$, 5-point Gauss–Hermite donor random-effects integration, LNA/AntagomiR inhibitor dose curves, and $3\times 3$ Schur-complement BLUP inversion.
5. **Pivotal Freedman–Lane WLS Reverse Deconvolution & Gauss–Markov Contrast Disambiguation (`reverse_inference.py`, `disambiguation.py`)**: Combines heteroscedastic WLS residual whitening, exact Acklam normal ISF + log-gamma $\chi^2$ tails, rotation-invariant nullspace projector clustering, and variance-weighted D-optimal RT-qPCR panel selection for collinear miRNA families.
6. **Sequence-Grounded Wet-Lab Protocol Compiler & Turnkey `EXT-03` Prospective Trial CLI (`protocol_card.py`, `ext03_trial.py`)**: Synthesizes universal zero-collision orthogonal Arm-4 rescue systems (`0` collisions across all $1,900+$ human 7mer seeds), `+`/`-` strand SpCas9 `H840A` Prime Editing (`pegRNA`) & `psiCHECK-2` (`PmeI`) constructs, exact survival-space critical APA $\psi^* / \Delta C_t^*$ witness RT-qPCR primers, non-central Student-$t$ block power plans, and fail-closed `mirage preregister-ext03` / `evaluate-ext03` workflows.
7. **26-Module `mirage_core` SDK, 14-Command `mirage` CLI, 4-Stage In-Memory Pipeline, & Zero-Dependency PEP 517 Wheel**: Provides composable `solve_equilibrium -> estimate_effects -> classify_candidates -> export_files` stages, `0700` OS-page-shared `mmap` CSR site stores, compiler-free pure-Python BigWig v4 integration (`bigwig_pure.py`), and air-gapped wheel builds (`pip wheel --no-deps --no-build-isolation .`).
8. **58-Library Controlled Ablation (`L0`–`L8` + LOLO) & External Mock-Controlled Replay Locks (`EXT-01` & `EXT-02`)**: Ships dual-process SHA-256 verified validation artifacts (`v1_24_0_library_benchmark.json`, `v1_24_0_ablation_table.md`, `v1_24_0_external_mock_validation.json`, `v1_24_0_external_study_table.md`, `counterexample_verification_v1_24_0.json`) with `239/239` unit & regression tests passing identically under both NumPy and pure-Python runtimes.

### Citation (`v1.24.0`)

Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.24.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21832889
