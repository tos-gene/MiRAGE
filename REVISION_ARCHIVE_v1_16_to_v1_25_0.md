# MiRAGE Cumulative Scientific & Engineering Revision Archive (`v1.16.0` → `v1.25.1`)

This Git-tracked technical reference archives **every scientific, biophysical, statistical, causal-inference, systems-architecture, SDK/CLI, Web UI, packaging, and benchmark-validation change from `MiRAGE v1.16.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 17`) through `MiRAGE v1.25.1` (`ANALYSIS_STATE_SCHEMA_VERSION = 31`, `CODE_PROVENANCE_VERSION = "MiRAGE-1.25.1"`)**. For itemized per-release prose notes, see [`CHANGELOG.md`](CHANGELOG.md); for bilingual GitHub Release Notes, see [`RELEASE_NOTES_v1_16_0_to_v1_25_0.md`](RELEASE_NOTES_v1_16_0_to_v1_25_0.md).

---

## 1. Master 22-Version Progression Ledger (`v1.16.0` → `v1.25.1`)

| Version | Release Date | State Schema | Canonical Preset | Key Architectural & Scientific Milestone | Verification Suite |
|---|---|---:|---|---|---|
| **`1.25.1`** | 2026-12-09 | **`31`** | `paper_benchmark_v1_25_1` | $\ln K_D$-orthogonal physical-UTR-decay `S3` (`EXT-01` `Down Hits@20 = 10.19`, LOLO `+0.86`; `EXT-02` `GSE52530` `+0.00` up / `+0.50` down), `79` Ensembl GRCh38 3′UTRs + `967` Turner/McCaskill `310.15 K` MRE $\Delta\Delta G_{\mathrm{open}}$ + `0`-parabola `L8`, unified 7-nt clash (`0.0`), Turner $P_{\mathrm{open}}$ post-tfx small-RNA de-biasing (`EXT-04` `HEK293T_miR-124` slope `3.95 -> 1.21`), 43-file `codeFilesSha256` live check, complete `epegRNA`/`ssODN` `EXT-03` kit, Web 8-vertex Shapley, `Origin: null` CSRF block, `0.91 ms` `.npz` TF cache, zero-tempdir `0.0-ULP` in-memory execution | Dual-backend tests (`NumPy` & `Pure-Py`), `27/27` counterexamples + real-DB paralog check, 43-file `EXT-01` + `EXT-02` + `EXT-04` dual-process SHA-256 locks (`100.0%` computational & public-GEO gate) |
| **`1.25.0`** | 2026-12-08 | **`31`** | `paper_benchmark_v1_25_0` | Unsupervised bivariate `S3` (spliced RefSeq 3′UTR lengths, `0` RNA-seq labels), zero-parameter physical `L8` (80S shadow $\times$ Turner stem opening at `310.15 K`), exact `P_adj`, cell-line `L9`, 3-quantity derepression contract & 3-tab Web UI + `POST /api/options/diff-rewire` 5th showcase, acyclic `_runtime.py` DAG (`0` `E402`), tail-`sys.meta_path` `.pth` `server` shim, `SOURCE_DATE_EPOCH` deterministic wheel, read-only `site-packages` & DNS/CSRF guards, `EXT-01` LOPO/LOCO/Zero-Site + blind `EXT-02` + `EXT-04` (`AGO2-IP`, `GSE196460` post-tfx, `AQ-seq`, `MIR125B1` KO + 70-allocation null), 10-min IDT `EXT-03` order kit, 100.0% computational & public-GEO readiness gate | Dual-backend tests (`NumPy` & `Pure-Py`), `28/28` counterexamples, `EXT-01` + `EXT-02` + `EXT-04` dual-process SHA-256 locks (`100.0%` computational & public-GEO gate) |
| **`1.24.1`** | 2026-12-07 | **`31`** | `paper_benchmark_v1_24_1` | Unified `mirna_token_resolver.py` (`>99.99%` `GSE140214` biological reads), native `inputType="aqseq"` (`5nt_linear`), `S1+CDS` decoy buffering, `>=250`-TF `S5` regulon, zero-copy CSR slice & batched transfer-matrix kernels, zero-tempdir `compare_cell_states`, one-way `server -> mirage_core` shim, `152` deduplicated SLAM-seq half-lives | `251/251` tests, `v1_24_1_*` replay locks |
| **`1.24.0`** | 2026-12-06 | **`31`** | `paper_benchmark_v1_24_0` | Two-Stage Occupancy/FWL Post-Binding Audit, dynamic `.npz` `site_type_orth_ols`, 150-gene MRE-free half-life atlas, `L0`–`L8` + LOLO ablation ledger, single-pass $O(\text{nnz})$ `AnnData` + $2^3=8$ Shapley `compare_cell_states` (`mirage diff-rewire`), emergent CVaR specificity $\mathcal{S}_\lambda(c)$ + Gauss–Hermite NLME expectation, survival-space APA $\psi^*/\Delta C_t^*$ RT-qPCR primers, turnkey `preregister-ext03`/`evaluate-ext03`, 6-module domain extraction (`-53.2%` monolith cut), `<5s` `benchmark --quick` | `239/239` tests (NumPy & Pure-Py), `28/28` counterexamples |
| **`1.23.5`** | 2026-12-06 | `30` | `paper_benchmark_v1_23_5` | Row-stochastic 3′UTR Markov `S1`, within-site-type $\ln K_D$-residualized `S3`, exact 1D Newton coupled isoform bounds (`0` threshold flips), unified $C^\infty$ `assayDurationHours` continuity, Gauss–Markov pairwise contrast identifiability, `+`/`-` strand `H840A` Prime Editing, 4-stage in-memory pipeline, zero-dependency PEP 517 wheel | `228+/228+` tests |
| **`1.23.4`** | 2026-12-05 | `29` | `paper_benchmark_v1_23_4` | Immutable-DB `.npz` biophysical sidecar (`S1`–`S5`), conservation-deficit seed sponge, cytoplasmic `pM` molarity, TargetScan zero-site blind-spot (`D1`) & titration sensors (`D2`), compiler-free `PureBigWigReader`, cross-process cooperative cancellation | Dual-process replay locks |
| **`1.23.3`** | 2026-12-04 | `28` | `paper_benchmark_v1_23` | Ribosome-swept `0.35x` low-affinity CDS decoy & synthesis ceiling, zero-pickle `0700` `mmap` CSR site store, closed-form 2-site Boltzmann solver, TargetScan vs MiRAGE split-view & 4 live showcases, `psiCHECK-2` `PmeI` oligos | `216+/216+` dual-backend parity |
| **`1.23.2`** | 2026-12-04 | `27` | `paper_benchmark_v1_23` | Zero-perturbation symmetric GC-aware CDS decoy, 35-nt cooperative horizon, smooth $C^1$ Euler-additive calibration, G:U wobble TDMD, exact Acklam/Gamma tails, rotation-invariant nullspace clustering, Freedman–Lane whitening, $3\times 3$ Schur NLME & inhibitor dose curve, Bell–McCaffrey/Fieller mediation, $O(\text{nnz})$ sparse `AnnData`, zero-collision orthogonal Arm-4 rescue | `216/216` tests, `28/28` counterexamples |
| **`1.23.1`** | 2026-12-04 | `26` | `paper_benchmark_v1_23` | Single-Hamiltonian $O(m\cdot w_{\text{loc}})$ transfer matrix + Grimson `[8,12] nt` onset, monotonic Tandem-APA $\lambda$ sweep, Woodbury full-transcriptome coupled bounds, full-rank $r_g$-df orthonormal Wald reverse inference, `PRAGMA query_only=ON` DB immutability | `212/212` tests |
| **`1.23.0`** | 2026-12-04 | `25` | `paper_benchmark_v1_23` | Boltzmann transfer matrix, $g_2$-mismatch `3prime_comp_2` rescue & ZSWIM8 TDMD detection, FWL BLAS permutations & $k\ge 3$ subspaces, Log-EC50 NLME, sum-to-zero batch-orthogonal mediation, modular `mirage_core` SDK & `mirage` CLI | `207/207` tests |
| **`1.22.6`**–**`1.22.2`** | 2026-12-03 | `24` | `paper_benchmark_v1_22_2` | 58-library `GSE140217`/`GSE140218` replay (`EXT-01`), frozen `GSE52530` & `GSE197483`/`GSE196460` external replays (`EXT-02`), descriptive 2+2 resampling, internal `miRBooking` dual mass-balance lock (`v1_22_6_*` tamper-test baseline), all-dose donor LODO holdout | `v1_22_6_*` replay locks |
| **`1.22.1`**–**`1.16.0`** | 2026-12-02 | `17`→`23` | `paper_benchmark_v1_20`..`v1_22` | Paralog-isolated `mirage_refdb_v4`, custom 3′UTR FASTA auto-scan, FWL `[1, cov_e]` simultaneous multi-family deconvolution, canonical 6-part site identity, hybrid `by_guide + by_family` McGeary $\ln K_D$ prior, `5nt_linear` loading, joint `(UTR, affinity, TF)` enclosures | `counterexample_verification_v1_{19_0,20_0,22_0,22_1}.json` |

---

## 2. `MiRAGE v1.25.0` (`Schema 31`) 24-Item Audit Remediation Specification (`G-01`–`G-24`)

| Consensus Pillar | Items | Implemented Capability & Mathematical / Systems Guarantee | Primary Modules |
|---|---|---|---|
| **Consensus ①: Zero-Overfitting Physics & Blind Holdout Firewall** | `G-03`, `G-08`–`G-13`, `G-15`, `G-16` | Unsupervised bivariate `S3` OLS (`context_score ~ 1 + predicted_ln_kd + ln(L_UTR_true)` on `120,676` static sites + `18,984` spliced RefSeq 3′UTR lengths, `0` RNA-seq labels, `|Spearman| < 0.015`); zero-parameter `L8` (80S shadow `1..21 nt` $\times$ Turner stem opening at `310.15 K`); exact `P_adj` (`exact_adjacent_pair_cooccupancy_from_marginals`); cell-line `L9`; `hsa-miR-1-2-3p` & `hsa-miR-107-3p` token resolution; blind `EXT-02` (`mimic_35pct` + Mock small-RNA only, Docker `miRBooking` lock) strictly separated from `EXT-04` (`GSE140214` `AGO2-IP`, `GSE196460` post-tfx small-RNA, `GSE310325` `AQ-seq`, `GSE259373`/`GSE259374` `MIR125B1` KO + 70-allocation null) and `EXT-01` LOPO/LOCO/Zero-Site audits. | `mirage_core/{atlas_sidecar,biophysics,mirna_token_resolver,presets}.py`, `scripts/{build_biophysical_sidecar,replay_geo_libraries,replay_external_hela,replay_modality_and_chronic}.py` |
| **Consensus ②: 3-Quantity Derepression Contract & 3-Tab Web Workbench** | `G-01`, `G-02`, `G-14`, `G-22` | Unified Web UI plots/tables on `calibrated_log2_fold_change`; separated physical eviction `calibrated_ago2_eviction_log2fc` (upward ranking), `baseline_repression_headroom_log2fc` ($\eta$ gated at `>= 0.25`, knee `0.15`), and `antagonistic_direct_vs_eviction_cancellation`; added 3-tab candidate table, 5-channel waterfall, Reverse MiRAGE `D6` qPCR disambiguation cards, `POST /api/options/diff-rewire` + 5th live showcase ($2^3=8$ Shapley), `aqseq -> 5nt_linear` auto-switch, preset non-snapback, and verified `reproduce_*.py` script generation. | `mirage_core/{engine_core,disambiguation,presets}.py`, `server/app.py`, `public/{index.html,app.js,styles.css}` |
| **Consensus ③: Acyclic DAG, Tail-`.pth` Shim, Deterministic Wheel, & Sub-75s `EXT-02`** | `G-04`, `G-05`, `G-07`, `G-18`–`G-21` | Eliminated all 6 `# noqa: E402` circular imports via `mirage_core/_runtime.py` (`30/30` standalone-importable modules); replaced physical `site-packages/server/` emission with `mirage_core_server_compat.pth` tail-`sys.meta_path` finder; enforced `SOURCE_DATE_EPOCH` bit-deterministic wheels/sdists, read-only `site-packages` safety, `BoundedThreadingHTTPServer`, `Host`/`Origin`/`Sec-Fetch-Site` guards, `_TM_TOPOLOGY_LOCK`, 0-ULP solver acceleration, and `>11.5 MB` sidecar/validation bloat pruning. | `_mirage_build_backend.py`, `mirage_core/{_runtime,_legacy_server_finder,engine_core}.py`, `server/app.py`, `scripts/prepare_geo_hek293t.py` |
| **Consensus ④: 10-Min IDT `EXT-03` Kit, Dual-Denominator Gate, & Publication Docs** | `G-06`, `G-17`, `G-23`, `G-24` | Upgraded `mirage design-ext03` with paste-ready `idt_dna_bulk_order.tsv`, `idt_rna_mimic_duplexes.tsv`, 3-stage `stage1_pilot_blank.tsv`, `>=3` donor preflight, and `MDES_80%` power audit; printed verbatim `epegRNA`/`ssODN`/`APA` primers in Markdown Protocol Cards; added `mirage doctor`, `mirage init-db`, and `mirage closed-loop-demo`; rewrote GitHub-MathJax-safe `README.md` & `METHOD_DESIGN.md`; and reported `COMPUTATIONAL_&_PUBLIC_GEO_READINESS: 100.0%` alongside the transparent `PROSPECTIVE_WETLAB_TRIAL_GATE (EXT-03)` ledger. | `mirage_core/{protocol_card,ext03_trial,cli}.py`, `scripts/evaluate_goal_criteria.py`, `README.md`, `METHOD_DESIGN.md` |

---

## 3. Package Inventory (`mirage_core` 32 Modules + Frozen `v1.25.1` Validation Locks)

- **Core Engine & SDK (`mirage_core/`)**: `__init__.py`, `__main__.py`, `_legacy_server_finder.py`, `_runtime.py`, `ago2_ip_and_funnel.py`, `atlas_sidecar.py`, `bigwig_pure.py`, `biophysics.py`, `cli.py`, `coupled_isoform_fast.py`, `disambiguation.py`, `dose_nlme.py`, `dose_series.py`, `engine_core.py`, `equilibrium.py`, `ext03_trial.py`, `io_sqlite.py`, `isoform_bounds.py`, `isomir_and_stoichiometry.py`, `mediation.py`, `mediation_pathway.py`, `mirna_token_resolver.py`, `pipeline.py`, `presets.py`, `protocol_card.py`, `reverse_engine.py`, `reverse_inference.py`, `sc_rewiring.py`, `sdk.py`, `site_store_csr.py`, `tf_regulon_curated.py`, `types_and_constants.py`.
- **Frozen Reproducibility & Validation Locks (`data/sidecars/` & `data/validation/`)**: `mirage_biophysical_atlas_v1_25_1.{npz,manifest.json}`, `v1_25_1_library_benchmark.json`, `v1_25_1_ablation_table.md`, `v1_25_1_external_protocol.json`, `v1_25_1_external_mock_validation.json`, `v1_25_1_external_study_table.md`, `v1_25_1_modality_and_chronic_benchmark.json`, `v1_25_1_modality_table.md`, `v1_25_1_replay_digests.json`, `counterexample_verification_v1_25_1.json`, `goal_evaluation_summary.json` (plus minimal tamper-test baseline `v1_22_6_*` and `counterexample_verification_v1_{19_0,20_0,22_0,22_1}.json`).

---

## 4. Portable Git Commit, Tag & Push Reference Commands (`v1.25.0`)

From the `MiRAGE` repository root (third-party downloads, local virtual environments, `dist/`, `data/results/`, and `data/reference.sqlite` remain excluded via `.gitignore`):

```bash
# 1. Inspect working tree and verify no ignored databases or local artifacts are staged
git status -s -b
git status --ignored -s

# 2. Stage all tracked, renamed, and pruned v1.25.0 release files
git add -A

# 3. Commit the v1.25.0 cumulative release
git commit -m "Release MiRAGE v1.25.0 (schema 31): unsupervised bivariate S3 & zero-parameter L8 physics, 3-quantity derepression contract & 3-tab Web UI, acyclic _runtime DAG & tail .pth shim, EXT-01/EXT-02/EXT-04 dual-process locks, and 10-min IDT EXT-03 kit"

# 4. Create annotated v1.25.0 release tag
git tag -a v1.25.0 -m "MiRAGE v1.25.0 (schema 31)"

# 5. Push main branch and semantic version tag to GitHub
git push origin main v1.25.0
```
