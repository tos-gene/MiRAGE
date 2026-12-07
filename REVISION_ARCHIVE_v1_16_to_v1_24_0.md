# MiRAGE Cumulative Scientific & Engineering Revision Archive (`v1.16.0` → `v1.24.0`)

This Git-tracked technical reference archives **every scientific, biophysical, statistical, causal-inference, systems-architecture, SDK/CLI, Web UI, packaging, and benchmark-validation change from `MiRAGE v1.16.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 17`) through `MiRAGE v1.24.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 31`, `CODE_PROVENANCE_VERSION = "MiRAGE-1.24.0"`)**. For itemized per-release prose notes, see [`CHANGELOG.md`](CHANGELOG.md); for bilingual GitHub Release Notes, see [`RELEASE_NOTES_v1_16_0_to_v1_24_0.md`](RELEASE_NOTES_v1_16_0_to_v1_24_0.md).

---

## 1. Master 19-Version Progression Ledger (`v1.16.0` → `v1.24.0`)

| Version | Release Date | State Schema | Canonical Preset | Key Architectural & Scientific Milestone | Verification Suite |
|---|---|---:|---|---|---|
| **`1.24.0`** | 2026-12-07 | **`31`** | `paper_benchmark_v1_24_0` | Two-Stage Occupancy/FWL Post-Binding Audit, dynamic `.npz` `site_type_orth_ols`, 150-gene MRE-free half-life atlas, `L0`–`L8` + LOLO ablation ledger, single-pass $O(\text{nnz})$ `AnnData` + $2^3=8$ Shapley `compare_cell_states` (`mirage diff-rewire`), emergent CVaR specificity $\mathcal{S}_\lambda(c)$ + Gauss–Hermite NLME expectation, survival-space APA $\psi^*/\Delta C_t^*$ RT-qPCR primers, turnkey `preregister-ext03`/`evaluate-ext03`, 6-module domain extraction (`-53.2%` monolith cut), `<5s` `benchmark --quick` | `239/239` tests (NumPy & Pure-Py), `28/28` counterexamples, `327/327` SW+DB gates (`329/330` total) |
| **`1.23.5`** | 2026-12-06 | **`30`** | `paper_benchmark_v1_23_5` | Row-stochastic 3′UTR Markov `S1`, within-site-type $\ln K_D$-residualized `S3`, exact 1D Newton coupled isoform bounds (`0` threshold flips), unified $C^\infty$ `assayDurationHours` continuity, Gauss–Markov pairwise contrast identifiability, `+`/`-` strand `H840A` Prime Editing, 4-stage in-memory pipeline, zero-dependency PEP 517 wheel | `228+/228+` tests, dual-process `v1_23_5_*` replay locks |
| **`1.23.4`** | 2026-12-05 | **`29`** | `paper_benchmark_v1_23_4` | Immutable-DB `.npz` biophysical sidecar (`S1`–`S5`), conservation-deficit seed sponge, cytoplasmic `pM` molarity, TargetScan zero-site blind-spot (`D1`) & titration sensors (`D2`), compiler-free `PureBigWigReader`, cross-process cooperative cancellation | Dual-process `v1_23_4_*` replay locks |
| **`1.23.3`** | 2026-12-04 | **`28`** | `paper_benchmark_v1_23` | Ribosome-swept `0.35x` low-affinity CDS decoy & synthesis ceiling, zero-pickle `0700` `mmap` CSR site store, closed-form 2-site Boltzmann solver, TargetScan vs MiRAGE split-view & 4 live showcases, `psiCHECK-2` `PmeI` oligos | `216+/216+` dual-backend parity |
| **`1.23.2`** | 2026-12-04 | **`27`** | `paper_benchmark_v1_23` | Zero-perturbation symmetric GC-aware CDS decoy, 35-nt cooperative horizon, smooth $C^1$ Euler-additive calibration, G:U wobble TDMD, exact Acklam/Gamma tails, rotation-invariant nullspace clustering, Freedman–Lane whitening, $3\times 3$ Schur NLME & inhibitor dose curve, Bell–McCaffrey/Fieller mediation, $O(\text{nnz})$ sparse `AnnData`, zero-collision orthogonal Arm-4 rescue | `216/216` tests, `28/28` counterexamples |
| **`1.23.1`** | 2026-12-04 | **`26`** | `paper_benchmark_v1_23` | Single-Hamiltonian $O(m\cdot w_{\text{loc}})$ transfer matrix + Grimson `[8,12] nt` onset, monotonic Tandem-APA $\lambda$ sweep, Woodbury full-transcriptome coupled bounds, full-rank $r_g$-df orthonormal Wald reverse inference, `PRAGMA query_only=ON` DB immutability | `212/212` tests |
| **`1.23.0`** | 2026-12-04 | **`25`** | `paper_benchmark_v1_23` | 13-nt footprint + 8–35 nt TNRC6 Boltzmann transfer matrix, $g_2$-mismatch `3prime_comp_2` rescue & ZSWIM8 TDMD detection, FWL BLAS permutations & $k\ge 3$ subspaces, Log-EC50 NLME, sum-to-zero batch-orthogonal mediation, modular `mirage_core` SDK & `mirage` CLI | `207/207` tests |
| **`1.22.6`** | 2026-12-03 | `24` | `paper_benchmark_v1_22_2` | Descriptive 2+2 external resampling, fixed transcript universe & dual mass-balance gate in internal `miRBooking`, matched RNA estimand & gene-panel SHA-256 gate in dose/prospective validators | `v1_22_6_*` replay locks |
| **`1.22.5`** | 2026-12-03 | `24` | `paper_benchmark_v1_22_2` | All-dose donor LODO holdout, single-donor mediation fragility flag, transcript-profile mass sharing in stoichiometric comparator, dual-process deterministic external replay | `v1_22_5_*` replay locks |
| **`1.22.4`** | 2026-12-03 | `24` | `paper_benchmark_v1_22_2` | Frozen `GSE52530` (HeLa) & `GSE197483`/`GSE196460` (HEK293T) external replays with tie-aware Top-20 scoring; separated competition background (`TPM > 0`) vs evaluation threshold (`TPM >= 1`) | `v1_22_4_*` replay locks |
| **`1.22.3`** | 2026-12-03 | `24` | `paper_benchmark_v1_22_2` | Sample-resolved 58-library (`34` HeLa + `24` HEK293FT) `GSE140217`/`GSE140218` logTPM + SOFT batch-matched contrast replay & `lsy-6` negative control audit | `v1_22_3_*` replay locks |
| **`1.22.2`** | 2026-12-02 | `24` | `paper_benchmark_v1_22_2` | Forward/inverse AGO2 loading symmetry, donor+batch-projected paired mediation contrasts, exchangeable biological-unit group permutation FDR, native 3′UTR compensatory audit | `counterexample_verification_v1_22_2.json` |
| **`1.22.1`** | 2026-12-02 | `23` | `paper_benchmark_v1_22` | Unified post-consolidation DB+FASTA site masking, pre-regularization rank & Moore–Penrose conditional deconvolution, 4-axis mediation audit, smooth $C^\infty$ apo-AGO2 turnover, 3-target donor dose calibration | `counterexample_verification_v1_22_1.json` |
| **`1.22.0`** | 2026-12-02 | `22` | `paper_benchmark_v1_22` | Purified paralog-isolated DB & $\lvert cs \rvert$-weighted `mean_isoform_ratio`, custom 3′UTR FASTA auto-scan across all endpoints, unindexed-guide background sponge (`0.35`), virtual 5′-isomiR & hairpin conservation, FWL `[1, cov_e]` simultaneous multi-family deconvolution | `counterexample_verification_v1_22_0.json` |
| **`1.20.0`** | 2026-12-01 | `21` | `paper_benchmark_v1_20` | Paralog-isolated `-2/-3` `target_guide_binding_site` & McGeary $\ln K_D$ prior, `5nt_linear` loading mode, curated DNA-binding `HUMAN_TF_REGULATORS`, multi-family ridge WLS, Welch unpaired clone & partial mediation HTTP endpoint | `counterexample_verification_v1_20_0.json` |
| **`1.19.0`** | 2026-11-30 | `20` | — | Continuous $C^1$ Hermite TF drive & exact 4-corner outer box enclosure, hybrid `by_guide + by_family` per-coordinate site resolution, 6-part site identity & 5-tuple `maskedSiteKeys`, donor-cluster HC2 wild bootstrap | `counterexample_verification_v1_19_0.json` |
| **`1.18.0`** | 2026-11-29 | `19` | — | Separated primary MRE (`primary_isoform_*`) vs TF-propagated (`isoform_*`) bounds with public API replay certification, canonical 6-part site key, stage-paired dose calibration & saturated one-sided lower bounds | Round-21 suite |
| **`1.17.0`** | 2026-11-28 | `18` | — | Separated `utr_only_*` vs joint `(UTR, affinity)` `isoform_*` certification & multiplexed per-gene Cartesian enumeration, complete merged `reproduciblePayloadOverrides`, `threeStageSupportedRnaDomain`, SVD design rank | Round-20 suite |
| **`1.16.0`** | 2026-11-27 | `17` | — | Prior GitHub baseline: joint `(site_affinity, utr_isoform_share)` bounds, simultaneous donor+batch rank identifiability, molar stoichiometry vs composition-robust DE separation, 3-record mediation concordance | Round-19 suite |

---

## 2. `MiRAGE v1.24.0` (`Schema 31`) Architectural & Scientific Specification

| Pillar ID | Domain | Implemented Capability & Mathematical Guarantee | Primary Modules |
|---|---|---|---|
| **`R2-P7` / `P1-1` / `P1-2`** | Two-Stage Orthogonal Biophysical Audit & Cellular Context | Decouples `stage1OccupancyAudit` (RBNS canonical seed hierarchy `8mer > 7mer-m8 > 7mer-A1 > 6mer`, 5-nt hard-core steric clash co-occupancy `== 0.0`, 18-nt TNRC6 cooperativity gain `+0.102839`, and length-normalized AGO2 density partial Spearman) from `stage2PostBindingOrthogonalAudit` (Frisch–Waugh–Lovell residualization of predicted and observed $\log_2\text{FC}$ on $\Delta\text{Occ}_g$ per contrast with exact $2^K$ / Rademacher cluster sign-flip permutation testing: mean residual Spearman `+0.032571`, `p = 0.001465`). Loads `site_type_orth_ols` dynamically from `mirage_biophysical_atlas_v1_24_0.npz`, expands MRE-free curated basal half-lives to 150 human genes, propagates `tissue_code` across all cytoplasmic `pM` calls, and exposes `stoichiometryMode` & `localAccessibilityMode`. | `mirage_core/biophysics.py`, `mirage_core/atlas_sidecar.py`, `scripts/build_biophysical_sidecar.py`, `data/sidecars/mirage_biophysical_atlas_v1_24_0.npz` |
| **`P0-2`** | Controlled 12-Layer Sequential (`L0`–`L8`) + Drop-One (`LOLO`) Ablation Ledger | Adds `ABLATION_LADDER_V1_24` reporting uncensored `(improvedCount / worsenedCount / tiedCount)` across all 58 deposited GEO libraries (`28` batch-matched contrasts) and `4` external mock-controlled cohorts, and splits benchmark Section 8 into `Table 8A` (Immutable Historical Release Archive `v1.7.0`–`v1.24.0` with `Harness Boundary` annotations) and `Table 8B` (Same-Harness Controlled Layer Progression). | `mirage_core/presets.py`, `scripts/replay_geo_libraries.py`, `scripts/run_benchmark_evaluation.py`, `data/validation/v1_24_0_ablation_table.md` |
| **`P2-4` / `Proposal B`** | Single-Pass $O(\text{nnz})$ `AnnData` & Exact $2^3=8$ Shapley Cell-State Rewiring | Implements `extract_expression_from_anndata_grouped` (CSR, CSC without transpose copy, COO, Dense, and Pure-Python matrices in one pass with per-cell `expm1`, zero-count omission, and Empirical Bayes `AGO2/AGO1/TNRC6A` stoichiometry regularization) and `compare_cell_states` (`mirage diff-rewire`) computing the exact 8-vertex Shapley decomposition $\Delta\Delta\log_2\text{FC}_g(A \to B) = \phi_M(g) + \phi_T(g) + \phi_R(g)$ (`<= 1e-12` residual), Grabisch–Roubens pairwise interactions, and CSP-clean `render_cell_state_rewiring_svg`. | `mirage_core/sdk.py`, `mirage_core/sc_rewiring.py`, `mirage_core/cli.py` |
| **`Proposal C` & `D`** | Emergent CVaR Specificity Index & Survival-Space Critical APA RT-qPCR Witness | Replaces heuristic occupancy hinge penalties with parameter-free CVaR Lagrangians $\mathcal{S}_\lambda(c) = \lvert E_{\text{direct}}^{\text{CVaR}_{25\%}}(c) \rvert - \lambda E_{\text{hijack}}^{\text{CVaR}_{5\%}}(c)$ (`\lambda \in \{0.5, 1.0, 2.0\}`) + 5-point Gauss–Hermite donor random-effects integration; derives exact survival-space critical distal APA usage $\psi^*$ and $\Delta C_t^* = -\log_2\psi^*$ (`±0.25 Ct` guard band) with SantaLucia (1998) + Owczarzy (2004) $T_m$-matched MRE-free primers (`design_apa_witness_qpcr_assay`) and UI Witness Mini-Bar SVGs. | `mirage_core/biophysics.py`, `mirage_core/protocol_card.py`, `mirage_core/dose_series.py`, `public/app.js` |
| **`P0-6`** | Turnkey Fail-Closed Two-Phase `EXT-03` Prospective Trial CLI | Adds `mirage preregister-ext03` (preflight NLME curve-invertibility check, Stage-1 BLUP donor lock, cryptographic `<sha256>.json` manifest, and blank blind-intake TSV generation) and `mirage evaluate-ext03` (7-gate parameter-immutable blinded evaluator enforcing temporal causality, RNA/sample alias disjointness, ITT donor denominators, `<= 2.0%` physical pipetting tolerance, and 4-arm SVD batch-orthogonal mediation). | `mirage_core/ext03_trial.py`, `mirage_core/disambiguation.py`, `mirage_core/cli.py`, `scripts/evaluate_goal_criteria.py` |
| **`P2-2` / `P2-5` / `P2-7` / `Proposal E`** | 6-Module Domain Extraction, `spawn` BLAS Safety, & `<5s` Quick Self-Audit | Extracts 6 domain modules (`isoform_bounds`, `ago2_ip_and_funnel`, `dose_series`, `mediation_pathway`, `reverse_engine`, `isomir_and_stoichiometry`), reducing `server/analysis.py` from `42,937` to `20,078` lines (`-53.2%`), configures `spawn` worker pools with single-thread BLAS initialization in `server/app.py`, and adds `<5s` 5-pillar `mirage benchmark --quick`. | `mirage_core/*.py`, `server/analysis.py`, `server/app.py` |

---

## 3. `MiRAGE v1.23.3`–`v1.23.5` (`Schema 28 → 30`) Specification Summary

- **Biophysical Sidecar Atlas & Purification (`mirage_core/atlas_sidecar.py`, `scripts/build_biophysical_sidecar.py`)**: Byte-for-byte read-only preservation of `data/reference.sqlite` while bundling `S1` (row-stochastic 3′UTR dinucleotide Markov non-conserved seed-sponge density subtracting conserved TargetScan mass), `S2` (cytoplasmic `freeAgo2ConcentrationPm`), `S3` (within-site-type $\ln K_D$-residualized context efficacy, $|r_S| \le 0.010$ across `120,676` reference sites), `S4` (tier/source/SD-provenanced MRE-free basal mRNA half-lives), and `S5` (pan-tissue vs lineage-specific signed TF regulons) inside `allow_pickle=False` `.npz` archives readable under both NumPy and pure Python.
- **Compiler-Free `mmap` CSR Site Store & Zero-Pickle Security (`mirage_core/site_store_csr.py`, `mirage_core/io_sqlite.py`)**: Replaced `/tmp/*.pkl` caches with `0700` user-owned OS-page-shared `np.load(..., mmap_mode="r", allow_pickle=False)` CSR stores and `zlib`-compressed state snapshots (`7.4x` smaller).
- **Exact 1D Newton Coupled Isoform Bounds & $C^\infty$ Time Continuity (`mirage_core/coupled_isoform_fast.py`, `mirage_core/biophysics.py`)**: Safeguarded 1D Newton free-guide mass balance across non-target Langmuir sites (`<= 1e-12` residuals) with analytical guard-band delegation (`0` `1.5x` threshold flips), plus unified `assayDurationHours` pre-steady-state relaxation across SDK, CLI, and Web API.
- **Gauss–Markov Disambiguation, Strand-Exact `H840A` Prime Editing, 4-Stage Pipeline, PureBigWig, & Zero-Dep PEP 517 Wheel (`disambiguation.py`, `protocol_card.py`, `pipeline.py`, `bigwig_pure.py`, `_mirage_build_backend.py`)**: Inverse-variance D-optimal panel selection with `eigh` Gauss–Markov contrast estimability, `+`/`-` strand SpCas9 `H840A` pegRNA PBS/RTT geometry, composable `solve_equilibrium -> estimate_effects -> classify_candidates -> export_files` pipeline, pure-Python Kent BigWig v4 reader, and stdlib-only PEP 517 wheel builder.

---

## 4. `MiRAGE v1.23.0`–`v1.23.2` (`Schema 25 → 27`) Specification Summary

- **Biophysical Core (`B-01`–`B-06`, `P1-01`–`P1-06`, `S-01`–`S-02`)**: Single-Hamiltonian 1D Boltzmann transfer matrix (`7-nt` clash, Grimson `[8, 12] nt` onset, `[13, 26] nt` plateau, `35-nt` horizon), zero-perturbation symmetric sequence-GC CDS decoy demand, transcript-grouped monotonic Tandem-APA threshold sweeps, uncontaminated $S_g^{(A)}$ synthesis headroom & smooth $C^1$ Euler-additive `calibrated_*_log2fc` channel attribution, G:U wobble & mismatch-loop ZSWIM8 TDMD coupling, and precursor-hairpin mass conservation ($W_{\text{hairpin}}^{0.72}$) with $-\Delta_{5'}$ MRE coordinate projection on 5′-isomiRs.
- **Statistical & Causal Inference (`S-01`–`S-06`, `P2-01`–`P2-06`)**: Full-precision Acklam normal ISF & log-space regularized incomplete gamma $\chi^2$ tails, rotation-invariant local nullspace projector clustering, Freedman–Lane heteroscedastic WLS residual whitening, full-rank orthonormal $r_g$-df Wald subspace detection, $3\times 3$ Schur-complement Hill–Langmuir NLME BLUP & LNA/AntagomiR dose curves, singleton-batch pruning + unclipped HC2 + exact Bell–McCaffrey `df` + bivariate Fieller 95% mediation CIs, and `donor_blup_calibrated` two-stage prospective gate.
- **Systems Architecture & Scientific UX (`E-01`–`E-06`, `D-01`–`D-06`)**: `PRAGMA query_only = ON` DB immutability, single-module server import, bidirectional `POST /api/jobs/submit` + `DELETE /api/jobs/<id>` cooperative cancellation, $O(\text{nnz})$ sparse `AnnData` pseudobulking + `ENSG` symbol resolution + `LINEAGE_MIRNA_ATLAS_PRIORS`, strict zero-inline-style CSP Web UI with interactive click-to-Protocol-Card SVGs, universal zero-collision Arm-4 rescue across all $1,900+$ human 7mer seeds, and non-central Student-$t$ power planning.

---

## 5. `MiRAGE v1.16.0`–`v1.22.6` (`Schema 17 → 24`) Summary

- **`v1.22.2`–`v1.22.6` (`Schema 24`)**: Sample-resolved 58-library `GSE140217`/`GSE140218` batch-matched contrast replay (`EXT-01`), frozen external `GSE52530` (HeLa) & `GSE197483`/`GSE196460` (HEK293T) dual-process replays (`EXT-02`), descriptive 2+2 resampling bounds, fixed transcript universe & dual mass-balance verification in internal `miRBooking`, all-dose donor LODO holdout, and SHA-256-locked prospective calibration & RNA panel verification.
- **`v1.22.0`–`v1.22.1` (`Schema 22 → 23`)**: Purified paralog-isolated `target_prediction` / `target_guide_binding_site` tables & $|cs|$-weighted `mean_isoform_ratio`, unified post-consolidation DB+FASTA site masking, custom 3′UTR FASTA auto-scanning across all endpoints, smooth $C^\infty$ apo-AGO2 turnover, physiological `0.35` unindexed-guide sponge sink, virtual 5′-isomiR support, FWL `[1, cov_e]` simultaneous multi-family deconvolution & Moore–Penrose equivalence groups, 4-axis mediation audit, and 3-target (`knownCalibratedDonor`, `observedCohortMean`, `newUnseenDonor`) dose recommendations.
- **`v1.16.0`–`v1.20.0` (`Schema 17 → 21`)**: Joint `(UTR, affinity, TF)` certified outer enclosures & standalone `reproduciblePayloadOverrides` public replay, canonical 6-part site identity & 5-tuple `maskedSiteKeys`, hybrid `by_guide + by_family` per-coordinate $K_D$ resolution, McGeary-2019 $\ln K_D$ fallback prior & `5nt_linear` loading mode, curated DNA-binding `HUMAN_TF_REGULATORS`, `threeStageSupportedRnaDomain` & contiguous unsaturated LODO dose gating, SVD rank-revealing crossover designs, donor-cluster HC2 wild bootstrap, and separated model/declared/concordant mediation verification.

---

## 6. Package Inventory (`mirage_core` 26 Modules + Validation Locks)

- **Core Engine & SDK (`mirage_core/`)**: `__init__.py`, `__main__.py`, `ago2_ip_and_funnel.py`, `atlas_sidecar.py`, `bigwig_pure.py`, `biophysics.py`, `cli.py`, `coupled_isoform_fast.py`, `disambiguation.py`, `dose_nlme.py`, `dose_series.py`, `equilibrium.py`, `ext03_trial.py`, `io_sqlite.py`, `isoform_bounds.py`, `isomir_and_stoichiometry.py`, `mediation.py`, `mediation_pathway.py`, `pipeline.py`, `presets.py`, `protocol_card.py`, `reverse_engine.py`, `reverse_inference.py`, `sc_rewiring.py`, `sdk.py`, `site_store_csr.py`, plus wheel-bundled `_resources/{data,public,sidecars,sql}`.
- **Frozen Reproducibility & Validation Locks (`data/sidecars/` & `data/validation/`)**: `mirage_biophysical_atlas_v1_24_0.{npz,manifest.json}`, `v1_24_0_library_benchmark.json`, `v1_24_0_ablation_table.md`, `v1_24_0_external_protocol.json`, `v1_24_0_external_mock_validation.json`, `v1_24_0_external_study_table.md`, `v1_24_0_replay_digests.json`, `counterexample_verification_v1_24_0.json`, `goal_evaluation_summary.json` (plus archived `v1_19_0`–`v1_23_5` verification records).

---

## 7. Portable Git Commit, Tag & Push Reference Commands (`v1.24.0`)

From the `MiRAGE` repository root (third-party downloads, local virtual environments, `dist/`, `data/results/`, and `data/reference.sqlite` remain excluded via `.gitignore`):

```bash
# 1. Inspect working tree and verify no ignored databases or local artifacts are staged
git status -s -b
git status --ignored -s

# 2. Stage all tracked and new v1.24.0 release files
git add \
  .gitignore \
  .gitattributes \
  pyproject.toml \
  _mirage_build_backend.py \
  MANIFEST.in \
  requirements.txt \
  LICENSE \
  CITATION.cff \
  CHANGELOG.md \
  README.md \
  METHOD_DESIGN.md \
  PUBLICATION_GUIDE_JA.md \
  THIRD_PARTY_DATA.md \
  DEPLOYMENT_LEGAL_CHECKLIST.md \
  SERVER_CONFIG.md \
  REVISION_ARCHIVE_v1_16_to_v1_24_0.md \
  RELEASE_NOTES_v1_16_0_to_v1_24_0.md \
  mirage_core/ \
  server/ \
  public/ \
  sql/ \
  scripts/ \
  tests/ \
  data/README.md \
  data/tissues.tsv \
  data/demo_mirna_input.csv \
  data/sidecars/ \
  data/validation/

# 3. Commit the v1.24.0 cumulative release
git commit -m "Release MiRAGE v1.24.0 (schema 31): two-stage biophysical audit, immutable NPZ sidecar atlas, 12-layer ablation, 2^3 Shapley single-cell rewiring, emergent CVaR dosing, APA witness RT-qPCR, turnkey EXT-03 CLI, and 26-module mirage_core SDK"

# 4. Create annotated v1.24.0 release tag
git tag -a v1.24.0 -m "MiRAGE v1.24.0 (schema 31)"

# 5. Push main branch and explicit semantic version tags to GitHub
git push origin main v1.17.0 v1.22.5 v1.24.0
```
