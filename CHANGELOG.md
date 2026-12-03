# Changelog (`MiRAGE v1.16.0` → `v1.22.5`)

All notable scientific, biophysical, statistical, causal-inference, user-interface, database-importer, and benchmark-evaluation changes from **MiRAGE `v1.16.0`** (`ANALYSIS_STATE_SCHEMA_VERSION = 17`) through **`v1.22.5`** (`ANALYSIS_STATE_SCHEMA_VERSION = 24`, with `v2.0.0` held pending external empirical cohorts and the prior build provisionally archived as `v1.22.0`) are documented below.

---

## [1.22.5] — 2026-12-03 (state schema 24)

- Hold out identified donors across all their cultures and doses. Report RNA endpoint compatibility separately from loaded-guide dose inversion. Flag adjusted mediation estimates that depend on a single donor.
- Split gene concentration across distinct modeled transcript profiles and share each profile's mass across equivalent IDs. The internal comparator computes one result for memory and TSV export.
- Rebuild both retrospective studies from frozen source inputs, repeat the primary analysis in a second process, and recompute both directional Top-20 intervals and direct-target effects from biological-sample evidence.
- Stream bootstrap contrasts and score the forward RNA outcome separately in the prospective gate.

## [1.22.4] — 2026-12-03 (state schema 24)

- Replay two frozen external GEO studies with both signed Top-20 endpoints, biological-unit uncertainty, and read-only source hashes.
- Separate the expressed competition background from the genome-wide scoring threshold and report the sensitivity of development results to shared batches and matched lsy-6 outcomes.
- Evaluate paired designs on donor differences and expose leave-one-donor-out rank stability. Preserve transcript ownership and consolidate identical-coordinate site annotations in the internal miRBooking export.
- Keep the 100% milestone tied to prospective experimental observations.

## [1.22.3] — 2026-12-03 (state schema 24)

- Replay the acute perturbations from sample-resolved GEO logTPM matrices and SOFT records, preserving batch-matched contrast definitions, biological replicate uncertainty and input provenance.

## [1.22.2] — 2026-12-02 (`ANALYSIS_STATE_SCHEMA_VERSION = 24`)

- Reuse the effective forward AGO2 loading law in supply counterfactuals. Check guide-level endpoint reconstruction and suppress mechanism assignments when reconstruction or finite-supply identification fails.
- Estimate paired mediation contrasts with donor and batch adjustment, including deletion, rescue, unrelated-control specificity and leave-one-donor-out sensitivity.
- Fit all new-donor dose-validation folds without the held-out donor's outcomes. Report skipped folds, training-supported ranges and prediction coverage before enabling a single-concentration recommendation.
- Report equivalence-group permutation p/q values and minimum attainable p independently of individual family identifiability.
- Validate per-library, mock-controlled and prospective evidence against the matching model, reference DB and versioned report structure. The prospective gate recomputes estimates from biological-unit observations.
- Provide a native 3′UTR audit for 3′ compensatory sites with exact transcript matching and independent binding controls. Mark historical embedded motifs as synthetic. Record the 1.5-fold candidate threshold regression.

## [1.22.1] — 2026-12-02 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.22.1"`, `ANALYSIS_STATE_SCHEMA_VERSION = 23`)

### 1. Unified Post-Consolidation DB + FASTA Site Masking & Affinity Overrides (`Issue ①`)
- **Single Post-Consolidation Site Pipeline (`load_candidates`, `simulate_expression_profile`, `evaluate_family_gene_with_site_usage`, `_auto_scan_utr_profiles_for_guide`)**: Pre-annotates custom 3′UTR FASTA sequences (`_annotate_verified_db_sites_on_utr_profiles`) once before candidate scoring and solver dispatch, merges `verifiedPhysicalDbSitesByOwner` and `corroboratingDbAnnotations` aliases, and applies `masked_site_keys` and `physical_site_affinity_overrides` identically across candidate ranking (`context_score` + `weighted_context_score`), discrete `stable_da`/`greedy`, continuous Langmuir modes, mediation verification, and Reverse MiRAGE—eliminating the partial-mask vs sequence-motif-deletion `1.5x` candidate inversion (`TESTPAIR` vs `CONTROL`).

### 2. Pre-Regularization Rank, Equivalence-Group Detection, & Moore–Penrose Deconvolution (`Issue ②`)
- **Order-Invariant Collinear Equivalence Groups & Exact Pre-Regularization Rank (`_run_option_reverse_mirage_impl`)**: Computes the covariate-projected weighted correlation Gram matrix $\tilde{C}_0$ and runs dual-backend symmetric eigendecomposition (`np.linalg.eigh` and pure-Python cyclic Jacobi) **before** regularization (`tol = 1e-6`). Pairwise collinear families ($\cos\theta_{ij} \ge 1 - 10^{-6}$) are collapsed into order-invariant equivalence groups (`equivalence_group_id`, `equivalence_group_z_score`, `equivalence_group_q_value`, `is_equivalence_group_significant = True`) while setting individual `conditional_q_value = None`, `joint_deconv_z_score = None`, and `is_significant = False`. Individually identifiable families use the exact unregularized Moore–Penrose pseudoinverse $\tilde{G}_0^+$ and report `unique_observed_target_count` and `residual_information_fraction` ($\eta_i = 1 - R_i^2$), requiring conditional unique-target identification under competing overlap.

### 3. Four-Axis Intracellular Mediation Audit, Partial-Observation Preservation, & Batch-Confounding Gate (`Issue ③`)
- **Explicit 4-Axis Mediation Evidence & Batch Estimability (`verify_specific_mediation_pathway`)**: Separates `baselineBindingVerified`, `deletionDependencySupported`, `loadingAndOccupancyShiftConcordant`, and `restorationRescueSupported` in `evidenceAxes`, preserves single-clone / incomplete post-perturbation `siteOccupancyShift` and `ago2LoadingShift` observations (never discarding opposite-direction shifts or substituting baseline `siteOccupancy`), checks additive `[X_arm, X_batch]` contrast estimability (`batchConfounded -> indeterminate_batch_confounded`), prevents summary booleans from overriding raw biological-unit rejections, and requires all 4 axes including a measured `restored` rescue arm for `completeIntracellularMediationProven = True`.

### 4. Smooth $C^\infty$ Stage-1 AGO2 Loading + Apo-AGO2 Turnover (`Issue ④`)
- **Eliminated `92%` Active-Fraction Discontinuity (`run_continuous_langmuir_simulation`, `run_option_mirna_perturbation`)**: Removed the `f_eff >= 0.92` boolean switch and `0.92` active-fraction ceiling across both `ngs` and `ago2_ip` paths, replacing them with a smooth steady-state loading law parameterized by `apo_ago2_turnover_ratio` ($\tau \ge 1.0$, default `1.0`, with smooth basal apo-AGO2 turnover floor $0.15 f_{\text{eff}}^4$, anchored at $A_b(W_0) = \rho f_{\text{eff}}$ for all $f_{\text{eff}} \in (0, 1]$) and reporting `unmeasuredTotalAgo2SensitivityRange` across $\tau \in \{1.0, 2.0, 4.0\}$.

### 5. Three-Target Dose Calibration & Leave-One-Donor-All-Doses-Out CV (`Issue ⑤`)
- **Separated Cohort Mean vs New-Donor Single-Point Recommendation (`evaluate_multistage_dose_calibration_series`, `run_option_mimic_dose_response`)**: Splits concentration recommendations into `recommendationByTarget = {"knownCalibratedDonor", "observedCohortMean", "newUnseenDonor"}`, exposes `perDonorDoseSummary` (`cohortMeanDoseNm`, `perDonorDoseNm`, `donorDoseRangeNm`, `donorFoldSpread`), and gates top-level `canRecommendSingleConcentrationNm` for new donors via `leave_one_donor_all_doses_out_cv` (requiring $\ge 2$ independent donors and small between-donor inverse fold error).

### 6. Dedicated `3prime_comp_2/3` FASTA Verifier, Coverage Consistency, & Evaluator Integrity (`Issue ⑥` & Section 3)
- **Dedicated 3′-Compensatory Sequence Verifier & Coverage Separation (`_annotate_verified_db_sites_on_utr_profiles`, `run_option_mirna_perturbation`)**: Verifies `3prime_comp_2`/`3prime_comp_3` DB sites exclusively via imperfect seed (`3 <= wc < 6`, `wc + wobble >= 4` in `g2..g7`) + $\ge 4$ contiguous WC pairs overlapping `g13..g16` (`0/49` cross-mode affinity transfers onto canonical `8mer`s, recording `reclassifiedDbSitesByOwner` as provenance only), and separates `db_target_coverage_status` from `target_coverage_status` (`custom_fasta_direct_targets_adopted`).
- **Benchmark Config Parity, Provenance Digests, & Strict Evaluator (`scripts/run_benchmark_evaluation.py`, `scripts/evaluate_goal_criteria.py`, `README.md`)**: Unified `_make_state_v14` `unindexed_guide_background_sink` default with `DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY` (`0.35`), added SHA-256 digests of effective configs, evaluated/direct gene sets, and LOO control definitions, updated `README.md` to the verified 28-perturbation table, excluded skipped tests from `ut_passed`, and validated `EXT-01..03` strictly by parsed JSON content rather than filename globs.

---

## [1.22.0] (Provisional — Held Prior to `v2.0.0`) — 2026-12-02 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.22.0"`, `ANALYSIS_STATE_SCHEMA_VERSION = 22`)

### 1. Purified Reference DB & Exact Isoform-Weighted Target Physics
- **Canonical vs. Paralog-Specific 3′-Compensatory Separation (`scripts/fetch_reference_data.py`, `data/reference.sqlite`)**: Purified `target_prediction` (`109,227` family–gene pairs) and `target_binding_site` so they contain `0` `-2`/`-3` 3′-compensatory rows, while normalizing all guide-specific 3′-compensatory rows in `target_guide_binding_site` (`49` rows) to `3prime_comp_2` / `3prime_comp_3`.
- **$|cs|$-Weighted `mean_isoform_ratio`**: Replaced unweighted arithmetic mean isoform ratios with $|cs|$-weighted `mean_isoform_ratio` during TargetScan import (e.g., `WT1` under `miR-132-3p/212-3p` resolved to `0.9711` rather than diluted by minor weak sites).
- **Cross-Gene Override Isolation & Multi-Site `3prime_comp` Summation (`server/analysis.py`)**: Isolated per-gene `gene_isoform_ratios` / `site_isoform_ratios` so overriding `FOXO1` never alters `KDM2A`'s exact nonlinear TargetScan `compute_weighted_cs_from_air` sum, and replaced single-site `min(wcs)` with multi-site summation on pure `3prime_comp_*` targets in Reverse MiRAGE.

### 2. Core Biophysical Equilibrium, Discrete Solver Parity, & `5' isomiR` Physics
- **Discrete Solver Mask & Site-Affinity Parity (`run_stable_matching`, `run_greedy_matching`)**: Enforced `masked_target_mirnas`, `masked_site_keys`, and `physical_site_affinity_overrides` identically across discrete `stable_da` and `greedy` modes as well as continuous Langmuir modes.
- **End-to-End Custom 3′UTR FASTA Auto-Scanning (`_auto_scan_utr_profiles_for_guide`)**: Automatically scans user-supplied 3′UTR FASTA sequences across `run_analysis`, `run_option_mirna_perturbation`, `run_option_mimic_dose_response` (adding `directTargetMeanFoldDrop` and `directTargetMeanLog2Drop` to CSV/JSON), and `run_option_stoichiometry_sensitivity`.
- **Anchored Physiological Apo-AGO2 Turnover on `ago2_ip` KO (`run_option_mirna_perturbation`)**: Anchored Stage-1 supply-loss perturbations (`crispr_ko`, `down_ko`, etc.) on `inputType == "ago2_ip"` to physiological apo-AGO2 turnover ($K_{\text{turn}} = 0.25 W_0$), preventing physical creation of `100%` loaded minor guides when an `80%`-dominant guide is knocked out, and unified `"baselineAgo2IpMeasurement"` state keys and `"matchingDiagnosticsDataB"`.
- **Physiological Unindexed-Guide Background MRE Sponge (`DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY = 0.35`)**: Enabled physiological background MRE buffering for unindexed endogenous guides (`backgroundSinkBoundAgo2PerMrna > 0`) while excluding explicitly user-masked guides (`maskedTargetMirnas`) so masked guides maintain `boundAgo2PerMrna == 0.0`.
- **Virtual 5′-Shifted `5' isomiR`, `5nt_linear` Bias Scaling, & Split-Hairpin Normalization (`isomir_precursor_arm_key`, `run_option_isomir`)**: Supported unindexed virtual 5′-cleavage isomiRs (`-iso5p-1`, `-iso5p+1`) when `isomirASequence` is supplied, scaled virtual isomiR loading against the canonical precursor's `appliedAgo2Bias`, conserved hairpin sublinear mass ($W_{\text{hairpin}}^{0.72}$) while normalizing `"coexist"` baseline active fraction to `activeMirnaFraction`, exported `"scenarioDiagnostics"` and `canonicalMinWitness`, and removed `[:8]` truncation on `_allAmbiguousWitnessesByGene`.
- **Stage-1/2 `[0, 1]` TF `direct_share` Outer Enclosures & Competitive Steric Site Displacement**: Propagated `[0.0, 1.0]` TF `direct_share` outer bounds (`WT1 -> MAMSTR`) identically whether FASTA is supplied in Step 1 or Step 2, added `competitive_steric_site_displacement` when overlapping endogenous sites are sterically displaced on a direct target, and tightened channel attribution sums to 8-decimal parity (`<= 1e-8`).

### 3. Reverse MiRAGE Multi-Family Statistical Inference
- **Frisch–Waugh–Lovell `[1, cov_e]` Simultaneous Deconvolution (`_run_option_reverse_mirage_impl`)**: Projected unclipped $-\log_2\text{FC}$ and Langmuir-saturated family susceptibility columns ($a_{\text{sat}} = a_k / (0.25 + a_k)$, normalized to mean `1.0` per target with unpenalized intercept and $10^{-4}\operatorname{diag}(G_0)$ ridge) simultaneously orthogonal to `[1, cov_e]`, eliminating omitted-variable and concave `cov_d` spill onto unperturbed abundant families (`|let-7 joint Z| < 2.0` under `miR-15/16` perturbation).
- **Asymmetric Subset Shadow Gating, Residual Sandwich Covariance, & Finite-Sample Empirical Bayes**: Flagged subset-family collinearity shadows via asymmetric containment $\max(J_{ij}, |T_i \cap T_j| / |T_i|) \ge 0.30$ (`miR-503` vs `miR-15/16`), propagated empirical replicate residual covariance $\hat{\Omega}_b$ and equivariant `conditional_perm_q_value` (`NumPy` and pure-Python Cholesky), applied chi-square median-unbiased empirical Bayes $s_0^2$ and `df = min(df_res, G - 2)`, honored `is_partial_baseline_panel` for loss-of-function eligibility, and added `files` dictionary aliases.

### 4. Causal Mediation Verification & Multi-Stage Empirical Dose Calibration
- **Selective `maskedTfDrivers` / `zero_tf` & Non-Binding Specificity Control Screening (`propagate_tf_cascade`, `run_option_mediation_verification`)**: Added `tfCascadeControl = "zero_tf"` and selective `maskedTfDrivers` (`WT1`, etc.), forwarded all Step-2 model overrides, screened non-binding $\le 5\%$-share endogenous control guides on `targetGene` (`COL1A1`), and isolated mediated channel shifts when direct and indirect effects oppose.
- **Honest 3-Arm Unpaired Clone Mediation & Exact 1-Sample `df` (`verify_specific_mediation_pathway`)**: Removed forged `restoredEffectLog2FC` on 3-arm unpaired clone designs (`restoredEffectLog2FC = None`, `quantitativeDeletionAndRestorationPassed = False`), added `quantitativeDeletionAndSpecificityPassed`, enforced exact 1-sample `df = n_intact - 1` on `z_intact`, and added concise input/output key aliases (`modelMediation`, `declaredExperimentAudit`, `experimentalConcordance`).
- **Alternating Donor-Offset WLS, Contiguous Identifiable Prefix Refit, & Capped Lower Bounds (`evaluate_multistage_dose_calibration_series`, `run_option_mimic_dose_response`)**: Supported multi-dose `pairedSampleId` donors, 12-iteration alternating donor-offset WLS on unbalanced multi-dose designs, contiguous lower-dose LODO prefix screening + parameter refit when upper boundary doses (`100 nM` / `500 nM`) saturate, replicate `df` pooling when lack-of-fit is absent, `maxTestedDoseNm` caps on `oneSidedLowerBoundNm` and `inverseDosePredictionInterval95Nm[0]`, and top-level `validationMaturityTier` synchronization.

### 5. CSP-Clean Web GUI (`v1.22.0` Provisional) & Benchmark Evaluator Alignment
- **Web Interface (`public/index.html`, `public/app.js`)**: Upgraded UI and preset profile (`paper_benchmark_v1_22`), updated `#empiricalDoseSeriesText` (3-dose multi-stage JSON) and `#mediationEvidenceJson` placeholders for lossless round-trip parsing, rendered `conditional_q_value`, `joint_deconv_z_score`, and `collinearity_shadow_of` in Reverse MiRAGE, attached expert overrides in `submitIsomirOption`, and maintained strict CSP compliance (`0` inline `style=` or `.style.`).
- **Benchmark Evaluator & Verification Suite (`scripts/run_benchmark_evaluation.py`, `scripts/generate_counterexample_verification.py`, `scripts/evaluate_goal_criteria.py`, `tests/test_analysis_flow.py`)**: Exported `enst_to_gene` in HEK293FT loader and wired `id_to_gene=hek.get("enst_to_gene")`, retained `"mock"` replicate columns in `load_replicate_library_matrix_override` and `compute_frozen_panel_between_sample_variance` (`mock_columns_by_cohort`), aligned `score_official_mirbooking_identical_inputs` to `_resolve_canonical_guide_db_site_records` + `[-6.5, +3.0]` $\ln K_D$, wired `run_section19_v1_20_0_round23_audits` and `"5nt_linear"` acute evaluation, replaced missing-archive self-diffs with honest `archived_json_not_present_in_bench_dir` records, and archived `data/validation/counterexample_verification_v1_22_0.json`.

---

## [1.20.0] — 2026-12-01 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.20.0"`, `ANALYSIS_STATE_SCHEMA_VERSION = 21`)

- **Paralog-Isolated 3′-Compensatory Site Resolution, McGeary Fallback $\ln K_D$ Prior, & `5nt_linear` Loading Mode**: Isolated paralog-specific `-2`/`-3` sites to `target_guide_binding_site` (preventing e.g. `hsa-miR-519d-3p` sites on `CTDSPL`/`OPCML`/`RBM24` from leaking onto canonical `hsa-miR-17-5p`), replaced `8.0 * cs` fallback with a McGeary-2019 site-type + context-score $\ln K_D$ prior clamped to `[-5.60, -0.50]`, and added `ago2LoadingMode = "5nt_linear"`.
- **Curated DNA-Binding TF Matrix & Cross-Endpoint Override Persistence**: Separated 19 RISC/RBP/cell-cycle non-TF proteins from `HUMAN_TF_REGULATORS`, masked missing genes in TF–target Pearson correlations without `0.0`-TPM imputation, supported 4/5-column `siteIsoformRatios`, and persisted Step-1 `utrSequences` across Step-2 endpoints.
- **Un-Truncated Joint `(UTR, Affinity, TF)` Bounds & Sequence-Preserving Replay**: Preserved Step-1 sequences and `verifiedPhysicalDbSitesByOwner` during `reproduciblePayloadOverrides` replay and removed `[:8]` TF truncation in coupled mode.
- **Multi-Family Ridge Deconvolution, Paired-Donor LODO Dose CV, & HTTP Mediation Endpoint**: Introduced joint multi-family ridge WLS in Reverse MiRAGE, paired multi-dose donor LODO CV + 2-parameter Langmuir Jacobian covariance in dose calibration, Welch unpaired CRISPR clone + partial mediation (`25%–95%`), HTTP `POST /api/options/mediation-verification`, and `data/validation/counterexample_verification_v1_20_0.json`.

---

## [1.19.0] — 2026-11-30 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.19.0"`, `ANALYSIS_STATE_SCHEMA_VERSION = 20`)

- **Continuous Gate-Free TF Drive & Exact 4-Corner Outer Box Enclosure**: Replaced hard `1e-6` UTR-share and `|fc1| >= 0.15` step gates with continuous direct-share weighting $s_t \in [0, 1]$, a $C^1$ cubic Hermite ramp on $(0.05, 0.15)$, interior 2-isoform simplex sampling `(0.85, 0.50, 0.15)`, and exact 4-corner monotonicity outer bounds.
- **Hybrid Per-Coordinate `by_guide + by_family` DB Site Resolution**: Preserved guide-specific biochemical $K_D$ on covered coordinates while supplementing uncovered canonical family coordinates (`45` recovered `(guide, gene)` pairs).
- **2-Step 6-Part Site Identity & 5-Tuple `maskedSiteKeys`**: Consolidated Step-1 `utrSequences`, rejected unversioned transcript overrides when distinct sequences share a base Ensembl ID, and added transcript-specific 5-tuple `(mirna, gene, start, end, transcriptId)` site masking.
- **Local Per-Dose LODO Identifiability, Causal-Direction Raw Mediation Gate, & Crossover Donor-Cluster HC2 Wild Bootstrap**: Restricted `validatedEmpiricalDomain` to contiguous $\ge 4$-dose LODO-identifiable windows with `maxTestedDoseNm`-capped lower bounds, required opposing per-unit `ago2LoadingShift` + `unrelatedControlLog2FC` specificity in raw mediation proof, and added FWL subset OLS + donor-cluster HC2 wild bootstrap (`data/validation/counterexample_verification_v1_19_0.json`).

---

## [1.18.0] — 2026-11-29 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.18.0"`, `ANALYSIS_STATE_SCHEMA_VERSION = 19`)

- **Separated Primary MRE (`primary_isoform_*`) vs. TF-Propagated Total-Effect (`isoform_*`) Bounds**: Recomputed dynamic TF shifts across every admissible `(UTR, affinity)` state with `<= 1e-8` public API replay verification.
- **Canonical 6-Part Site Key `(gene, versioned_transcript_or_seq_hash, owner, coordinate_system, start, end)`**: Enforced deterministic `__utr_seq_<sha16>__` ordering, duplicate-key rejection, and row-order invariance across all overrides.
- **Stage-Paired Dose Calibration & Decoupled Forward vs. Inverse `nM` Identifiability**: Paired observables strictly within `(doseKey, pairedSampleId, cultureId, batchId)` units (`unpairedStageIntegrationAudit` for disjoint cultures) and gated single-`nM` recommendations on finite two-sided 95% inverse PIs.
- **Unified Estimand Resampling, Global Mock Donor Collapse, & Coverage-Separated `miRBooking`**: Unified point and bootstrap estimands, required explicit `independentBiologicalUnits >= 2` and `residualDf >= 1` in mediation audits, collapsed mock replicates globally by `donorId`, and gated partial-coverage external `miRBooking` outputs cleanly.

---

## [1.17.0] — 2026-11-28 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.17.0"`, `ANALYSIS_STATE_SCHEMA_VERSION = 18`)

- **Separated `utr_only_*` vs. Joint `(UTR, Affinity)` `isoform_*` Certification & Multiplexed Per-Gene Cartesian Enumeration**: Separated conditional UTR-only diagnostics from primary joint `(UTR, affinity)` bounds and enumerated local per-gene mixed site-affinity combinations (`<= 64`) under uncoupled modes.
- **Complete Merged `reproduciblePayloadOverrides` Public Replay**: Merged user-supplied and witness `siteAffinityOverrides` + `utrIsoformProfiles` (`inherit_user_overrides = False`) for `<= 1e-8` standalone public replay.
- **Three-Stage Supported Empirical Dose Domain (`threeStageSupportedRnaDomain`)**: Prevented loading-only high-dose measurements from expanding RNA-validated concentration domains.
- **Shared SVD Rank-Revealing Design Matrix, Paired Bootstrap, `np.nan` Missingness Mask, & Scope-Exact Mediation**: Unified SVD rank truncation ($s_i > 10^{-8}$) across DE and paired-donor resampling without `0.0` imputation, unified single-pass perturbation resolution across MiRAGE and `miRBooking`, locked biological-unit panel denominators, and enforced scope-exact `(targetGene, perturbedMirna, site/guide)` mediation matching.

---

## [1.16.0] — 2026-11-27 (`CODE_PROVENANCE_VERSION = "MiRAGE-1.16.0"`, `ANALYSIS_STATE_SCHEMA_VERSION = 17`)

- **Baseline Release**: Joint `(site_affinity, utr_isoform_share)` bounds in `5' isomiR` & perturbation, simultaneous donor+batch Gram–Schmidt rank identifiability (`staggered` chain confounding rejection) & technical-replicate collapse, `[0, 1]` site-occupancy validation & empirical dose-domain extrapolation exclusion, stoichiometry (`tpm_matrix`) vs. composition-robust DE (`median_of_ratios`) separation, perturbation-bound `miRBooking` provenance + `0.0`-KO continuity, fail-closed missing-cohort panel variance, and 3-record model-experiment mediation concordance separation.
