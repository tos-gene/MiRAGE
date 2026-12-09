# MiRAGE `v1.25.1` Online Methods & Mathematical Specification

MiRAGE (**MicroRNA and RNA matching Algorithm for Global transcriptome evaluator**, `v1.25.1`, state schema `31`, canonical preset `paper_benchmark_v1_25_1`) models post-transcriptional miRNA regulation as a **closed-system intracellular chemical-potential equilibrium** coupled to **1D statistical-mechanical site cooperativity**, **potential-outcomes counterfactual attribution**, **full-rank Frisch–Waugh–Lovell reverse inference**, and **prospective wet-lab experimental design**.

---

## 1. Reference-Data Boundary, Token Resolution, & Unsupervised Biophysical Sidecar Atlas (`S1`–`S5`)

### 1.1 Read-Only Reference Database & miRBase Nomenclature Resolution
Operator-built reference tables (`data/reference.sqlite`, opened exclusively with `PRAGMA query_only = ON` and verified via lossless IEEE-754 `float.hex()` SHA-256 content signatures across all 7 reference tables) separate physical 3'UTR intervals (`target_physical_site`, unit steric capacity `1`) from mature-guide-specific biochemical affinities (`target_guide_binding_site`, storing $\ln K_D$ from McGeary et al., *Science* 2019 alongside TargetScanHuman 8.0 nonlinear isoform-weighted `AIR` and `WCS` from Agarwal et al., *eLife* 2015).

Input small-RNA, **AQ-seq**, microarray, or empirical **AGO2-IP** identifiers are resolved deterministically by `mirage_core/mirna_token_resolver.py`:
1. QC/spike-in/rRNA/tRNA/adapter rows are excluded *before* biological denominator normalization.
2. Composite slash/semicolon tokens (`let-7a/let-7c`) are split equally across resolved mature human guides.
3. miRBase v23.1 precursor-locus-infixed mature labels (`hsa-miR-1-2-3p -> hsa-miR-1-3p`, `hsa-let-7a-1-5p -> hsa-let-7a-5p`) and single-arm-verified stem suffixes (`hsa-miR-107-3p -> hsa-miR-107`, `hsa-miR-217-5p -> hsa-miR-217`) resolve unambiguously without guessing ambiguous dual-arm stems.

### 1.2 Zero-Pickle Unsupervised Biophysical Sidecar (`mirage_biophysical_atlas_v1_25_1.npz`)
To keep `data/reference.sqlite` (`120,676` family-level conserved physical MREs in `target_binding_site`; `228,049` mature-guide-resolved rows in `target_guide_binding_site`, of which `225,953` carry canonical `8mer`/`7mer-m8`/`7mer-A1` context & $\ln K_D$ pairs) 100% byte-for-byte immutable while eliminating static sequence confounders, MiRAGE packages a `240,701`-byte (`< 250 KB`) `allow_pickle=False` `.npz` sidecar built with **zero perturbation RNA-seq training labels** (`perturbationRnaSeqLabelsUsed = 0`):

- **`S1` (Conservation-Deficit 3'UTR Seed Sponge)**: Row-stochastic human 3'UTR dinucleotide Markov transition probabilities ($\sum_j P_{ij} = 1$, stationary $\pi P = \pi$) estimate expected cytoplasmic non-conserved 7mer seed demand across `2,064` seeds per guide, subtracting already-enumerated conserved TargetScan 3'UTR sites so conserved MREs are never double-counted. True longest spliced coding 3'UTR lengths $L_{\mathrm{UTR},g}$ (`18,984` human coding genes from `hg38_refFlat.txt.gz`, clamped reference mean $L_{\mathrm{ref}} = 2507.4\text{ nt}$) normalize per-sample sponge capacity around $L_{\mathrm{ref}}$.
- **`S2` (Cytoplasmic Molarity & Empirical-Bayes Cell-Line Stoichiometry `L9`)**: Converts dimensionless free-guide fractions into cytoplasmic free-AGO2 concentrations ($\mathrm{pM}$) and, under `stoichiometryMode = "lineage_and_ago_mrna_calibrated"`, shrinks cell-line/tissue `AGO2:mRNA` stoichiometry priors (`HeLa`, `HEK293T`, `HepG2`, `K562`, HPA tissues) smoothly with sample mRNA `AGO1..4` and `TNRC6A` abundance via Empirical Bayes.
- **`S3` (Unsupervised $\ln K_D$-Orthogonal Physical-Distance-Decay Post-Binding Efficacy)**: Raw TargetScan `context_score` embeds biochemical seed affinity ($\ln K_D$, already governing Stage-1 physical occupancy $\theta$) alongside physical 3'UTR poly(A)/stop-codon recruitment distance attenuation ($L_{\mathrm{UTR},g}$; Grimson et al., 2007; Agarwal et al., 2015; McGeary et al., 2019). Canonical `v1.25.1` (`s3_mode = "kd_orthogonal_physical_utr_decay"`) orthogonalizes `context_score` strictly against seed $\ln K_D$ within each canonical site type $t \in \{\text{8mer}, \text{7mer-m8}, \text{7mer-A1}, \text{6mer}\}$ across all `225,953` guide-resolved sites (`119,901` family sites when $L_{\mathrm{UTR}}$ is omitted):

$$\widehat{\mathrm{CS}}_t(\ln K_D) = \alpha_{0,t} + \alpha_{1,t}\ln K_D, \qquad \phi_{\mathrm{ctx}}(s) = \mathrm{clip}\!\left(0.55 + 0.95\,\mathrm{clip}\!\left(\widehat{\mathrm{CS}}_{t(s)}(\ln K_{D,s}) - \mathrm{CS}_s,\, -0.22,\, 0.45\right),\, 0.24,\, 1.35\right)$$

and multiplies $\phi_{\mathrm{ctx}}(s)$ by physical 3'UTR length recruitment attenuation ($L_{\mathrm{ref}} = 2507.4\text{ nt}$, $\gamma = 0.03$):

$$\psi_{\mathrm{dist}}(L_{\mathrm{UTR}}) = \mathrm{clip}\!\left(\left(\frac{L_{\mathrm{ref}}}{\max(200,\, L_{\mathrm{UTR}})}\right)^{0.03},\, 0.85,\, 1.15\right), \qquad e_s^{\mathrm{orth}} = \mathrm{clip}\!\left(\phi_{\mathrm{ctx}}(s)\,\psi_{\mathrm{dist}}(L_{\mathrm{UTR},g}),\, 0.18,\, 1.35\right)$$

eliminating Stage-1 affinity double-counting ($\lvert\rho(e^{\mathrm{orth}}, \ln K_D)\rvert = 0.00187 < 0.002$) while preserving monotone physical UTR-length decay ($\rho(e^{\mathrm{orth}}, \ln L_{\mathrm{UTR}}) = -0.4348$, $e(300\text{ nt}) > e(6000\text{ nt})$). Immutable historical modes `s3_mode = "bivariate_utr_flat_v1_25_0"` (`paper_benchmark_v1_25_0`) and `s3_mode = "kd_only_v1_24"` (`paper_benchmark_v1_24_1`, 13-nt clash) remain separately preserved without aliasing.
- **`S4` (`166` Literature SLAM-seq Genes / `21,106`-Gene Provenance-Tiered Basal mRNA Half-Lives)**: Curated Herzog 2017 / Agarwal & Kelley 2022 human basal half-lives $\tau_{1/2,g}$ (`166` Tier-0 literature genes, `1,564` Tier-1 functional-class priors, `19,376` Tier-2 median fallbacks; zero MRE double-counting) for pre-steady-state turnover relaxation (`assayDurationHours`).
- **`S5` (`261`-TF / `1,688`-Edge Signed Direct Human Regulons & Seed-Verified Ensembl GRCh38 3'UTRs)**: Curated direct `CollecTRI` / `DoRothEA-A` / `TRRUST v2` signed edges (`excludeLineageSpecificTfEdges = True` by default on pan-tissue runs, cached with unmasked sparse `.npz` co-expression correlations), `79` canonical human Ensembl GRCh38 3'UTR sequences (`79/79` seed-verified), `967` precomputed `310.15 K` Turner (2004) / McCaskill local MRE opening energies $\Delta\Delta G_{\mathrm{open}}$, and `60` HeLa AGO2-RIP reference enrichment genes.

---

## 2. Closed-System Single-Hamiltonian AGO2 Equilibrium & 3-Quantity Derepression Contract

### 2.1 Three-Stage Guide Loading & Apo-AGO2 Turnover
Given raw guide counts $R_m$, MiRAGE transforms guide supply according to measurement modality:
- **Standard Ligation Small-RNA-seq (`inputType = "ngs"`, `ago2LoadingMode = "calibrated"`)**: $w_m = b_{5'}(m)\, R_m^{0.72}$, combining human AGO2 MID-domain $5'$-nucleotide affinity ($b_{\mathrm{U}} = 1.00, b_{\mathrm{A}} = 0.94, b_{\mathrm{C}} = 0.62, b_{\mathrm{G}} = 0.58$; Frank et al., *Nature* 2010) with sublinear loading saturation.
- **4N-UMI Deduped `AQ-seq` (`inputType = "aqseq"`, `ago2LoadingMode = "5nt_linear"`)**: $w_m = b_{5'}(m)\, R_m^{1.0}$ (adapter-ligation compression removed by 4N UMI absolute quantification).
- **Empirical `AGO2-IP` (`inputType = "ago2_ip"`, `ago2LoadingMode = "linear"`)**: $w_m = R_m$ (composition measured directly inside loaded AGO2 while keeping total cellular AGO2 saturation fraction independent unless `observedCellularAgo2OccupancyFraction` is assayed). When post-transfection exposure is assayed via fixed-adapter TruSeq **total small-RNA** rather than `AGO2-IP` (`postPerturbationAgo2Ip.exposureAssayType = "total_small_rna"`), MiRAGE first removes T4 RNA ligase intramolecular-hairpin exclusion via the zero-parameter `310.15 K` Turner (2004) / McCaskill mature-guide unfolded openness $C_m^{\mathrm{deb}} = R_m / P_{\mathrm{open}}(s_m)$ and then applies $b_{5'}(m)\,(C_m^{\mathrm{deb}})^{0.72}$ saturable RISC chaperone loading.

Loaded cellular AGO2 capacity scales dynamically with apo-AGO2 proteasomal turnover ratio $\tau = 2.5$ (Smibert et al., 2013; Elkayam et al., 2017) when total guide supply expands or contracts.

### 2.2 Strictly Convex Grand Potential & Exact 1D Boltzmann Transfer Matrix
Let $u_c = \ln F_c^{\mathrm{free}}$ denote the log free concentration of guide equivalence class $c$, and let each steric/cooperative 3'UTR component on gene $g$ be decomposed into disjoint isoform subpopulations $(w_M, M)$. Coupled guide mass conservation minimizes the strictly convex grand-canonical potential:

$$\Phi(\mathbf{u}) = \sum_c \left(e^{u_c} - F_c^{\mathrm{tot}} u_c + \sum_{s \in \mathcal{U}_c} m_s \ln(1 + K_s e^{u_c})\right) + \sum_{g, M} m_g w_M \ln Z_{g,M}(\mathbf{u})$$

where $\mathcal{U}_c$ includes isolated canonical sites, `0.35x K_a` 80S ribosome-swept transient CDS decoys (`cdsDecoyDemandFraction = 0.30`), and non-overlapping `S1` non-conserved 3'UTR seed sponges (`nonconservedSeedSpongeFraction = 0.25`). Within each multi-site component $M$, the 1D Boltzmann transfer matrix enforces **7-nt hard-core AGO2 footprint steric exclusion** ($d \le 7\text{ nt} \Rightarrow \omega(d) = 0$) and **smooth 8–35 nt Grimson–TNRC6 avidity** ($\omega(d) > 1$ for $8 \le d \le 35\text{ nt}$, plateauing at $13\text{–}26\text{ nt}$).

Site marginals $\theta_r = \partial \ln Z / \partial \ln z_r$, the globally symmetric positive-definite Hessian $H_{ab}(\mathbf{u}) = \partial^2 \Phi / \partial u_a \partial u_b \succ 0$, and exact adjacent empty-interior pair co-occupancies:

$$P_{\mathrm{adj}}(a, b) = \frac{\omega(g_{ab})\, z_a z_b}{Z_{g,M}} \le \min(\theta_a, \theta_b)$$

derive from the identical partition function $Z_{g,M}$ and converge quadratically to mass-balance residual $\le 10^{-13}$ via Cholesky–Newton with Armijo backtracking.

Under optional sensitivity probe `L8` (`localAccessibilityMode = "ribosome_and_structure_shielded"`), statistical weights $z_r$ are modulated by a **strictly zero-free-parameter** physical accessibility multiplier combining the `1–21 nt` 80S termination-codon footprint shadow (Grimson et al., 2007; flat `1.0` beyond `21 nt`, with zero heuristic central-UTR parabola) with the exact `310.15 K` Turner (2004) / McCaskill partition-function stem-opening Boltzmann factor $1 / (1 + \exp(\Delta\Delta G_{\mathrm{open}} / RT))$ ($RT = 0.6163\text{ kcal mol}^{-1}$) computed over $\pm 40\text{ nt}$ flanking UTR windows (`967` sites precomputed in the sidecar, live O($L^3$) McCaskill dynamic programming on user-supplied UTR FASTAs).

### 2.3 Coupled Steady-State Survival, Synthesis-Ceiling Calibration, & 3-Quantity Derepression Contract
In the baseline state (**Data A**), multiplicative preparation factor $R_g = T_g^{(0)} / T_g^{\mathrm{match}(A)}$ anchors post-equilibrium expression to observed baseline TPM $T_g^{(0)}$ while recording physical baseline survival $S_g^{(A)} \in (0, 1]$ and post-transcriptional repression headroom $H_g^{(A)} = -\log_2 S_g^{(A)} \ge 0$. Under coupled steady-state kinetics (`coupled_steady_state_kinetic`), perturbed transcript concentration updates self-consistently as $m_g^{(B)} = m_g^{(0)} S_g(\boldsymbol{\theta}^{(B)})$, yielding raw regulatory shift $\Delta\log_2 S_g = \log_2(S_g^{(B)} / S_g^{(A)})$.

Channel-continuous amplitude calibration (`calibrate_perturbation_log2fc`) projects direct (`perturbed_mirna_log2fc`, gain $g_{\mathrm{dir}} = 1.84$) and endogenous displacement (`endogenous_displacement_log2fc`, gain $g_{\mathrm{ind}} = 2.25$) smoothly without step discontinuities while enforcing the physical mRNA synthesis conservation ceiling $\hat{y}_g^{\mathrm{post}} \le H_g^{(A)}$ (post-transcriptional RISC eviction cannot create mRNA faster than unrepressed transcription).

Because physiological AGO2 eviction typically yields $+0.20\text{ to }+0.45\text{ log}_2\mathrm{FC}$ (`1.15x–1.37x`) rather than `>=1.5x` transcriptional bursts, MiRAGE enforces a **3-Quantity Derepression Contract**:
1. **Physical AGO2-Eviction Amplitude (`calibrated_ago2_eviction_log2fc`)**: Primary sort key for non-target (`MRE_pert = 0`) upward hijack triage, equal to calibrated endogenous displacement $\hat{C}_g + \hat{O}_g + \hat{N}_g^{\mathrm{evict}}$ excluding direct repression and secondary TF cascades.
2. **Regularized Brake-Release Gauge (`fractional_derepression_eta`, $\eta_g^{\mathrm{hijack}} \in [0, 1]$)**: Fraction of basal endogenous repression headroom released by AGO2 eviction with smooth knee $\kappa = 0.15\text{ log}_2\mathrm{FC}$, displayed in the Web UI strictly as a mechanistic gauge when $H_g^{(A)} \ge 0.25\text{ log}_2\mathrm{FC}$.
3. **Standardized Hijack Specificity (`competition_hijack_z_score`, $Z_{\mathrm{hijack}}$)**: Within-perturbation Z-score across expressed non-target genes, accompanied by an explicit Tug-of-War cancellation flag (`antagonistic_direct_vs_eviction_cancellation`) whenever direct repression ($\hat{D}_g \le -0.08$) and endogenous AGO2 eviction ($E_g \ge +0.10$) oppose each other on the same transcript.

---

## 3. Five-Channel Counterfactual Attribution, Certified Isoform/APA Bounds, & $2^3=8$ Shapley Rewiring

### 3.1 Euler-Additive 5-Channel Potential-Outcomes Attribution
Holding baseline site occupancies fixed except for one causal subset at a time (`evaluate_gene_counterfactual_channels`) and applying Euler-homogeneous calibrated projection (`decompose_calibrated_channels`) decomposes every gene's calibrated fold change with machine-exact zero residual:

$$\hat{y}_g = \hat{\Delta}_{g,\mathrm{perturbed}} + \hat{\Delta}_{g,\mathrm{sibling}} + \hat{\Delta}_{g,\mathrm{other}} + \hat{\Delta}_{g,\mathrm{nonlinear}} + \hat{\Delta}_{g,\mathrm{TF}}$$

### 3.2 Certified Joint `(3'UTR Isoform, Affinity)` Bounds & Exact APA Witness RT-qPCR
When transcript isoform shares (`tandem_apa` or `ale`) or site affinities are uncertain, MiRAGE certifies outer and constructively achieved $[\min, \max]$ $\log_2\mathrm{FC}$ intervals via Charnes–Cooper linear-fractional programming, 1D Krawczyk interval branch-and-bound, and rank-1 Woodbury coupled equilibrium snaps. Whenever unmeasured distal tandem-APA shortening causes a sign flip or `1.5x` threshold crossing, `design_apa_witness_qpcr_assay` solves the exact survival-space critical distal usage fraction:

$$\psi_g^* = \frac{2^{y_{\mathrm{thr}}} - 2^{y_{\mathrm{short}}}}{2^{y_{\mathrm{long}}} - 2^{y_{\mathrm{short}}}}, \qquad \Delta C_t^* = -\log_2 \psi_g^*$$

and designs SantaLucia (1998) / Owczarzy (2004) $T_m$-matched proximal-common vs distal-extended MRE-free RT-qPCR primer pairs.

### 3.3 Exact $2^3 = 8$ Shapley Cell-State Competition Rewiring (`compare_cell_states`)
To explain why an identical miRNA perturbation produces different—or sign-inverted—responses across two cell states $A$ and $B$, MiRAGE restricts evaluation strictly to co-expressed genes ($\mathrm{TPM}_g \ge \tau$ in both states) and solves all $2^3 = 8$ vertices of the counterfactual equilibrium cube over endogenous miRNome composition ($M$), background mRNA sponge pool ($T$), and Empirical-Bayes stoichiometry ratio ($R$), yielding exact Shapley attributions with zero additivity residual:

$$\hat{y}_g(B) - \hat{y}_g(A) = \phi_g^{(M)} + \phi_g^{(T)} + \phi_g^{(R)}$$

---

## 4. Full-Rank FWL Multi-Family Reverse Inference & SVD Contrast Disambiguation (`D6`)

Given a differential expression profile (`log2FC + SE`), single post-treatment table, or multi-replicate matrix with a 4-level design (`donor`, `biosample`, technical re-measurement, `batch`), **Reverse MiRAGE** (`mirage_core/reverse_engine.py`, `mirage_core/reverse_inference.py`):
1. Verifies linear-model treatment contrast rank identifiability $\mathrm{rank}([X_0, \mathbf{t}]) = \mathrm{rank}(X_0) + 1$, rejecting batch-confounded or zero-unit-df designs (`analytic_q_value = null`).
2. Projects gene expression onto an orthonormal residual basis $Q_2 \in \mathbb{R}^{N \times \mathrm{df}_{\mathrm{res}}}$ to compute Wu & Smyth (2012) `limma::camera` inter-gene correlation `VIF` and exact block-stratified or donor-level exchangeable permutations.
3. Deconvolves collinear seed families (`219` families $\times 2$ directions $= 438$ hypotheses) via Frisch–Waugh–Lovell Moore–Penrose regression controlling `[1, 3'UTR targetability, baseline log-expression]`, rotation-invariant nullspace leverage clustering of near-collinear family subspaces, pivotal Freedman–Lane heteroscedastic WLS residual whitening, and $r_g$-df quadratic Wald statistics.
4. Designs variance-weighted D-optimal RT-qPCR tie-breaker gene panels (`design_collinear_subspace_disambiguation`, `D6`) and certifies Gauss–Markov pairwise contrast estimability ($\mathbf{e}_a - \mathbf{e}_b \in \mathrm{row}(W^{1/2} X_{\mathrm{panel}})$) via symmetric eigendecomposition.

---

## 5. Emergent CVaR Dose Calibration, 4-Arm Rescue Design, & Prospective `EXT-03` Validation

<a id="v1224-prospective-validation"></a>

### 5.1 Emergent CVaR Specificity Window & Boundary-Exact NLME Donor BLUP
Across the 5%–50% exogenous loading sweep, `compute_emergent_specificity_sweet_spot` maximizes the parameter-free CVaR Lagrangian:

$$\mathcal{S}_\lambda(c) = \lvert E_{\mathrm{direct}}^{\mathrm{CVaR}_{25\%}}(c)\rvert - \lambda\, E_{\mathrm{hijack}}^{\mathrm{CVaR}_{5\%}}(c), \qquad \lambda \in \{0.5, 1.0, 2.0\}$$

integrating between-donor $\log\mathrm{EC}_{50}$ heterogeneity via 5-point probabilists' Gauss–Hermite quadrature and boundary-exact $3\times 3$ Schur-complement Hill–Langmuir NLME empirical-Bayes BLUP inversion ($S_d(0) \equiv S_0$).

### 5.2 Batch-Orthogonal 4-Arm Mediation & Zero-Collision Arm-4 Prime-Editing / Oligo Synthesis
`verify_specific_mediation_pathway` audits 4 experimental arms (`Intact WT`, `Mediator MRE/KO Deletion`, `Orthogonal Arm-4 Restored Rescue`, and `Unrelated Control`) using sample-weighted Modified Gram–Schmidt batch-orthogonal OLS, unclipped HC2 standard errors, exact matrix-eigenvalue Bell–McCaffrey Satterthwaite degrees of freedom, and bivariate Fieller 95% mediated-fraction confidence sets.

`build_wetlab_protocol_card` screens synthetic `(mutant MRE, orthogonal rescue mimic)` pairs against all `1,900+` endogenous human miRBase 7mer seeds (`0` endogenous seed collisions while preserving $5'$-$g_1$ MID loading preference and MRE GC content), outputs Promega `psiCHECK-2` (`XhoI`/`PmeI`) cloning duplexes, strand-exact SpCas9 `H840A` nickase `epegRNA` + nicking sgRNA + asymmetric HDR `ssODN` sequences, and non-central Student-$t$ power plans.

### 5.3 Fail-Closed Three-Stage Prospective Wet-Lab Trial (`EXT-03`)
`mirage design-ext03` -> `mirage preregister-ext03` -> `mirage evaluate-ext03` executes a 3-stage prospective trial with zero post-hoc tuning:
1. **Stage 1 ( Pilot Dose-to-AGO2 Calibration, No Held-Out Target RNA Leakage)**: `>= 2` full-curve reference donors (`4` doses: `1, 3, 10, 30 nM`) + `>= 3` prospective BLUP test donors (`2` anchor AGO2-IP/AQ-seq doses: `1, 15 nM`, strictly zero held-out target RNA measurements).
2. **Stage 2 (Cryptographic Preregistration Lock)**: `mirage preregister-ext03` verifies monotonic curve invertibility, computes each donor's exact BLUP target concentration `nM` and preregistered non-zero acceptance interval (`<= 2.0%` physical pipetting tolerance), and writes `<sha256>.json` prior to RNA measurement.
3. **Stage 3 (Blinded Held-Out RNA & 4-Arm Rescue Evaluation)**: `mirage evaluate-ext03` and `validate_prospective_rna_trial` enforce temporal causality (`registeredAt` before Stage-3 `measuredAt`), sample/unit alias disjointness, intention-to-treat donor denominators, and 4-arm batch-orthogonal mediation concordance (`MDES_80%` certified at `N >= 4` biological clones per arm).

---

## Appendix A. Legacy Discrete 1-to-1 Molecule-Level Deferred Acceptance (`stable_da`)

For molecule-level discrete sensitivity comparisons (`matchingMode = "stable_da"`), MiRAGE converts normalized miRNA and mRNA profiles into integer virtual molecule populations ($N_{\mathrm{miRNA}} = 12{,}000$, $N_{\mathrm{mRNA}} = 250{,}000$ default), ranks both streams one molecule at a time via decrement-and-rerank, trims applicants to the active AGO2 fraction, and solves the unique applicant-optimal 1-to-1 Gale–Shapley Deferred Acceptance matching (`blocking_pairs = 0`) under coupled mass-action utilities:

$$U_{\mathrm{app}}(m_i, g_k) = A_{m,g}\left(\frac{c_g - k}{c_g + 1}\right)^{\beta}\left(1 - 0.15\frac{\mathrm{mol\_id}(g_k)}{N_{\mathrm{mRNA}}}\right), \qquad U_{\mathrm{rec}}(g_k, m_i) = A_{m,g}\left(1 - 0.25\frac{i}{N_{\mathrm{active}}}\right)$$

with default $\beta = 1.5$ and cooperative multi-site Hill repression ($h = 1.45, s_0 = 0.28$), applying the same baseline calibration factor $R_g$ to evaluate **Data B** against **Data A**.
