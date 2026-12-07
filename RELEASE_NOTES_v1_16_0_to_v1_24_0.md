# MiRAGE v1.24.0 — Cumulative Release Notes (`v1.16.0` → `v1.24.0`)

**Tag**: `v1.24.0` | **State Schema**: `17` (`v1.16.0`) → `31` (`v1.24.0`) | **Provenance**: `MiRAGE-1.24.0` | **License**: MIT

This cumulative release integrates **all 19 versions of scientific, biophysical, statistical, causal-inference, and systems-engineering advances from `MiRAGE v1.16.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 17`) through `MiRAGE v1.24.0` (`ANALYSIS_STATE_SCHEMA_VERSION = 31`)** (`v2.0.0` remains reserved pending completion of prospective multi-donor wet-lab cohort `EXT-03`).

---

## 1. Eight Major Scientific & Engineering Advances Since `v1.16.0`

1. **Single-Hamiltonian 1D Boltzmann Transfer Matrix & Two-Stage Orthogonal Biophysical Audit (`mirage_core/biophysics.py`)**
   - Replaces independent-site Langmuir approximations and post-hoc distance heuristics by embedding **7-nt steric clash exclusion** and **8–35 nt TNRC6 multivalent avidity** (Grimson `[8, 12] nt` onset, `[13, 26] nt` plateau, `35-nt` horizon) directly inside the grand-canonical partition function $\ln Z$, marginal site occupancies $\theta_r = \partial \ln Z / \partial \ln z_r$, and exact Newton covariance $\mathrm{Cov}(I_a, I_b) = \partial^2 \ln Z / (\partial \ln z_a \, \partial \ln z_b)$.
   - Establishes a decoupled **Two-Stage Orthogonal Biophysical Audit**:
     - **Stage-A (Physical Occupancy Invariants)**: Verifies canonical RBNS seed hierarchy (`8mer > 7mer-m8 > 7mer-A1 > 6mer`), exact zero co-occupancy under 5-nt steric clash (`0.0`), 18-nt TNRC6 cooperativity gain (`+0.102839`), and length-normalized AGO2 density partial correlation.
     - **Stage-B (Occupancy-Conditioned Post-Binding Residual Audit)**: Applies Frisch–Waugh–Lovell (FWL) residualization of predicted and observed $\log_2\text{FC}$ on $\Delta\text{Occ}_g$ per contrast with cluster sign-flip permutation inference across 28 acute GEO contrasts (`mean residual Spearman = +0.0326`, two-sided `p = 0.001465`).

2. **Immutable-DB Zero-Pickle Biophysical Sidecar Atlas (`S1`–`S5`, `mirage_core/atlas_sidecar.py`)**
   - Keeps `data/reference.sqlite` strictly read-only (`PRAGMA query_only = ON`) while shipping a compact, wheel-bundled `allow_pickle=False` sidecar (`mirage_biophysical_atlas_v1_24_0.npz`, readable identically under NumPy and pure-Python stdlib):
     - **`S1` (Markov Seed Sponge)**: Row-stochastic human 3'UTR dinucleotide Markov non-conserved seed-sponge capacities across `2,064` 7mer seeds after subtracting conserved TargetScan 3'UTR mass.
     - **`S2` (Cytoplasmic Molarity & Stoichiometry)**: Tissue- and cell-volume-calibrated cytoplasmic free AGO2 molarity (`freeAgo2ConcentrationPm` in `pM`) plus `stoichiometryMode` (`fixed_canonical` vs. `lineage_and_ago_mrna_calibrated`).
     - **`S3` (Orthogonal Post-Binding Context Efficacy)**: Dynamic `.npz` within-site-type OLS orthogonalization removing McGeary biochemical $\ln K_D$ confounding from post-binding context scores (`pure_context_orthogonal`, reducing within-class Spearman correlation across `120,676` sites to $\lvert r_S \rvert \le 0.010$).
     - **`S4` (MRE-Free Basal Half-Lives & Relaxation Kinetics)**: Curated basal mRNA half-lives across `150` human reference genes (tier/source/SD-provenanced, free of MRE-count circularity) paired with $C^\infty$ pre-steady-state relaxation (`assayDurationHours`).
     - **`S5` (Scoped Signed TF Regulons)**: Explicit separation of generic pan-tissue TF edges from lineage-specific literature regulons (`PMID`-tagged, excluded by default on pan-tissue runs).

3. **Single-Pass $O(\text{nnz})$ Sparse `AnnData` Pseudobulking & Exact $2^3 = 8$ Shapley Cell-State Competition Rewiring (`mirage_core/sdk.py`, `sc_rewiring.py`)**
   - Aggregates CSR, CSC (without `.tocsr()` copy allocation), COO, Dense, and Pure-Python single-cell count matrices in a single pass with per-cell `expm1` transformation and Empirical Bayes `AGO2/AGO1/TNRC6A` stoichiometry regularization.
   - Decomposes differential perturbation response $\Delta\Delta\log_2\text{FC}_g(A \to B)$ between two cell states across all $2^3 = 8$ counterfactual vertices into **miRNA supply shift $\phi_M(g)$**, **competitor transcriptome shift $\phi_T(g)$**, and **RISC stoichiometry shift $\phi_R(g)$** (`residual <= 1e-12`, exposed via `MirageEngine.compare_cell_states` and `mirage diff-rewire`).

4. **Emergent CVaR Therapeutic Specificity Curves & Boundary-Exact 3D Schur NLME Donor Dosing (`biophysics.py`, `dose_nlme.py`, `dose_series.py`)**
   - Eliminates arbitrary occupancy hinge penalties in favor of parameter-free Conditional Value-at-Risk Lagrangians $\mathcal{S}_\lambda(c) = \lvert E_{\text{direct}}^{\text{CVaR}_{25\%}}(c) \rvert - \lambda E_{\text{hijack}}^{\text{CVaR}_{5\%}}(c)$ ($\lambda \in \{0.5, 1.0, 2.0\}$), deriving therapeutic sweet-spot doses directly from thermodynamic curvature separation between direct-target repression and endogenous RISC hijack derepression.
   - Supports both synthetic mimic and LNA/AntagomiR inhibitor dose curves, 5-point Gauss–Hermite donor random-effects integration, $3 \times 3$ Schur-complement BLUP inversion, and all-dose Leave-One-Donor-Out (LODO) cross-validation across `knownCalibratedDonor`, `observedCohortMean`, and `newUnseenDonor` targets.

5. **Pivotal Freedman–Lane WLS Reverse Deconvolution & Gauss–Markov Contrast Disambiguation (`reverse_inference.py`, `disambiguation.py`)**
   - Combines `[1, cov_e]` Frisch–Waugh–Lovell simultaneous multi-family regression, Freedman–Lane heteroscedastic WLS residual whitening, full-precision Acklam normal ISF + log-gamma $\chi^2$ tail probabilities, and rotation-invariant local nullspace projector clustering for $k \ge 3$ collinear miRNA subspaces.
   - Designs minimal variance-weighted D-optimal RT-qPCR target panels (`collinearDisambiguationPlans`) with exact `eigh` Gauss–Markov pairwise contrast estimability checks.

6. **Sequence-Grounded Wet-Lab Protocol Compiler & Turnkey Fail-Closed `EXT-03` Prospective Trial CLI (`protocol_card.py`, `ext03_trial.py`)**
   - Automatically synthesizes **universal zero-collision orthogonal Arm-4 rescue pairs** (`0` seed collisions across all `1,900+` human endogenous 7mer seeds), strand-exact `+`/`-` SpCas9 `H840A` Prime Editing (`pegRNA` PBS/RTT) and `psiCHECK-2` (`PmeI`) constructs, **exact survival-space critical distal APA $\psi^*$ and $\Delta C_t^* = -\log_2\psi^*$ witness RT-qPCR primers** (SantaLucia 1998 + Owczarzy 2004 $T_m$-matched), and non-central Student-$t$ block power plans.
   - Provides cryptographic two-phase prospective trial lock/evaluation commands (`mirage preregister-ext03` and `mirage evaluate-ext03`) enforcing temporal causality, alias-disjoint RNA intake, ITT donor denominators, and 4-arm SVD batch-orthogonal mediation.

7. **26-Module `mirage_core` SDK, 14-Command `mirage` CLI, 4-Stage Zero-CSV Pipeline, & Zero-Dependency PEP 517 Wheel**
   - Decomposes the platform into 26 focused modules (`server/analysis.py` monolith reduced by `-53.2%`), exposing composable in-memory stages (`solve_equilibrium -> estimate_effects -> classify_candidates -> export_files`), `0700` user-owned OS-page-shared `mmap` CSR site caches (eliminating `/tmp` pickle RCE surfaces), a compiler-free pure-Python Kent BigWig v4 reader (`bigwig_pure.py`), and an offline stdlib PEP 517 build backend (`_mirage_build_backend.py`).

8. **Strict-CSP Interactive Web Workbench & Dual-Process SHA-256 External Benchmark Locks (`EXT-01` & `EXT-02`)**
   - Delivers zero-inline-style CSP SVG visualizations (TargetScan 4-quadrant divergence atlas, hyperbolic competition phase portrait, 5-channel counterfactual waterfall, 4-arm mediation forest plot, APA witness mini-bars, and 4 one-click non-linear discovery showcases) plus cross-process cooperative job cancellation (`DELETE /api/jobs/<id>`).
   - Ships dual-process SHA-256-locked reproducibility artifacts across **58 deposited GEO libraries** (`28` batch-matched acute contrasts with full `L0`–`L8` sequential + Leave-One-Layer-Out `LOLO` ablation ledger) and **frozen external mock-controlled cohorts** (`GSE52530` HeLa & `GSE197483`+`GSE196460` HEK293T), with `239/239` unit and scientific regression tests passing identically under both NumPy and pure-Python runtimes.

---

## 2. Cumulative 19-Version Progression Summary (`v1.16.0` → `v1.24.0`)

| Version | Date | Schema | Key Scientific, Statistical & Engineering Milestones |
|---|---|---:|---|
| **`v1.24.0`** | 2026-12-07 | **`31`** | Two-Stage Occupancy/FWL Post-Binding Audit, dynamic `.npz` `site_type_orth_ols`, 150-gene MRE-free half-life atlas, 12-layer (`L0`–`L8` + LOLO) ablation ledger, single-pass $O(\text{nnz})$ `AnnData` + $2^3$ Shapley `diff-rewire`, emergent CVaR specificity + Gauss–Hermite NLME expectation, survival-space APA $\Delta C_t^*$ RT-qPCR primers, turnkey `preregister-ext03`/`evaluate-ext03` CLI, 6-module extraction (`-53.2%` monolith cut), `<5s` `benchmark --quick` |
| **`v1.23.5`** | 2026-12-06 | **`30`** | Row-stochastic 3'UTR Markov `S1`, within-site-type $\ln K_D$-residualized `S3`, exact 1D Newton coupled isoform bounds (`0` `1.5x` threshold flips), $C^\infty$ `assayDurationHours` continuity, Gauss–Markov pairwise contrast identifiability, `+`/`-` strand `H840A` Prime Editing, 4-stage in-memory pipeline, zero-dependency PEP 517 wheel |
| **`v1.23.4`** | 2026-12-05 | **`29`** | Immutable-DB `.npz` biophysical sidecar (`S1`–`S5`), conservation-deficit seed sponge, cytoplasmic `pM` molarity, TargetScan zero-site blind-spot (`D1`) & titration sensors (`D2`), pure-Python BigWig v4 reader, cross-process cooperative job cancellation |
| **`v1.23.3`** | 2026-12-04 | **`28`** | Ribosome-swept `0.35x` low-affinity CDS decoy & synthesis ceiling, zero-pickle `0700` `mmap` CSR site store, closed-form 2-site Boltzmann solver, TargetScan vs. MiRAGE split-view & 4 live showcases, `psiCHECK-2` `PmeI` oligos |
| **`v1.23.2`** | 2026-12-04 | **`27`** | Zero-perturbation symmetric GC-aware CDS decoy, 35-nt cooperative horizon, smooth $C^1$ Euler-additive calibration, G:U wobble TDMD, exact Acklam/Gamma tails, rotation-invariant nullspace clustering, Freedman–Lane whitening, $3 \times 3$ Schur NLME & inhibitor dose curves, Bell–McCaffrey/Fieller mediation, $O(\text{nnz})$ sparse `AnnData`, zero-collision orthogonal Arm-4 rescue |
| **`v1.23.1`** | 2026-12-04 | **`26`** | Single-Hamiltonian $O(m \cdot w_{\text{loc}})$ transfer matrix + Grimson `[8, 12] nt` onset, monotonic Tandem-APA $\lambda$ sweep, Woodbury full-transcriptome coupled bounds, full-rank $r_g$-df orthonormal Wald reverse inference, `PRAGMA query_only = ON` DB immutability |
| **`v1.23.0`** | 2026-12-04 | **`25`** | 13-nt footprint + 8–35 nt TNRC6 Boltzmann transfer matrix, $g_2$-mismatch `3prime_comp_2` rescue & ZSWIM8 TDMD detection, FWL BLAS permutations & $k \ge 3$ subspaces, Log-EC50 NLME, sum-to-zero batch-orthogonal 4-arm mediation, modular `mirage_core` SDK & `mirage` CLI |
| **`v1.22.6`** | 2026-12-03 | `24` | Descriptive 2+2 external resampling bounds, fixed transcript universe & dual mass-balance check in internal `miRBooking`, matched RNA estimand & gene-panel SHA-256 gate in dose/prospective validators |
| **`v1.22.5`** | 2026-12-03 | `24` | All-dose donor LODO holdout, single-donor mediation fragility flag, transcript-profile mass sharing in stoichiometric comparator, dual-process deterministic external replay |
| **`v1.22.4`** | 2026-12-03 | `24` | Frozen `GSE52530` (HeLa) & `GSE197483`/`GSE196460` (HEK293T) external replays with tie-aware Top-20 scoring; separated competition background (`TPM > 0`) vs. evaluation threshold (`TPM >= 1`) |
| **`v1.22.3`** | 2026-12-03 | `24` | Sample-resolved 58-library (`34` HeLa + `24` HEK293FT) `GSE140217`/`GSE140218` logTPM + SOFT batch-matched contrast replay & `lsy-6` negative-control audit |
| **`v1.22.2`** | 2026-12-02 | `24` | Forward/inverse AGO2 loading symmetry, donor+batch-projected paired mediation contrasts, exchangeable biological-unit group permutation FDR, native 3'UTR compensatory audit |
| **`v1.22.1`** | 2026-12-02 | `23` | Unified post-consolidation DB+FASTA site masking, pre-regularization rank & Moore–Penrose conditional deconvolution, 4-axis mediation audit, smooth $C^\infty$ apo-AGO2 turnover, 3-target donor dose calibration |
| **`v1.22.0`** | 2026-12-02 | `22` | Purified paralog-isolated DB & $\lvert cs \rvert$-weighted `mean_isoform_ratio`, custom 3'UTR FASTA auto-scan across all endpoints, unindexed-guide background sponge (`0.35`), virtual 5'-isomiR & hairpin mass conservation, FWL `[1, cov_e]` simultaneous multi-family deconvolution |
| **`v1.20.0`** | 2026-12-01 | `21` | Paralog-isolated `-2/-3` `target_guide_binding_site` & McGeary $\ln K_D$ prior, `5nt_linear` loading mode, curated DNA-binding `HUMAN_TF_REGULATORS`, multi-family ridge WLS, partial mediation HTTP endpoint |
| **`v1.19.0`** | 2026-11-30 | `20` | Continuous $C^1$ Hermite TF drive & exact 4-corner outer box enclosure, hybrid `by_guide + by_family` per-coordinate site resolution, 6-part site identity & 5-tuple `maskedSiteKeys`, donor-cluster HC2 wild bootstrap |
| **`v1.18.0`** | 2026-11-29 | `19` | Separated primary MRE (`primary_isoform_*`) vs. TF-propagated (`isoform_*`) bounds with public API replay certification, canonical 6-part site key, stage-paired dose calibration & saturated one-sided lower bounds |
| **`v1.17.0`** | 2026-11-28 | `18` | Separated `utr_only_*` vs. joint `(UTR, affinity)` `isoform_*` certification & multiplexed per-gene Cartesian enumeration, complete merged `reproduciblePayloadOverrides`, `threeStageSupportedRnaDomain`, SVD design rank |
| **`v1.16.0`** | 2026-11-27 | `17` | Prior GitHub baseline: joint `(site_affinity, utr_isoform_share)` bounds, simultaneous donor+batch rank identifiability, molar stoichiometry vs. composition-robust DE separation, 3-record mediation concordance |

---

## 3. Upgrade & Compatibility Notes

- **Analysis State Schema (`ANALYSIS_STATE_SCHEMA_VERSION = 31`)**: Previously saved `data/results/<jobId>/analysis_state.json` snapshots from `v1.16.0` (schema `17`) through `v1.23.5` (schema `30`) are cleanly rejected to guarantee provenance integrity; re-run Step 1 (`fit_baseline` / baseline simulation) after upgrading.
- **Reference SQLite Database (`data/reference.sqlite`)**: Uses the paralog-isolated `mirage_refdb_v4` schema while remaining strictly read-only at runtime. Rebuild locally from official upstream sources if upgrading from `v1.16.0`:
  ```bash
  python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms
  ```
- **60-Second Quickstart & Offline Wheel Build**:
  ```bash
  python3 scripts/init_db.py --reset --with-demo-data
  python3 -m mirage_core benchmark --quick --db data/reference.sqlite
  python3 -m pip wheel --no-deps --no-build-isolation -w dist .
  ```

---

## 4. Citation (`v1.24.0`)

Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.24.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21832889
