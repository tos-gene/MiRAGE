# MiRAGE `v1.25.6` Online Methods & Mathematical Specification

MiRAGE (**MicroRNA and RNA matching Algorithm for Global transcriptome evaluator**, `v1.25.6`, state schema `31`, canonical preset `paper_benchmark_v1_25_6`) models post-transcriptional miRNA regulation as a **closed-system intracellular chemical-potential equilibrium** coupled to **1D statistical-mechanical site cooperativity**, **potential-outcomes counterfactual attribution**, **full-rank Frisch–Waugh–Lovell reverse inference**, and **prospective wet-lab experimental design** (see [`DESIGN_DECISIONS_v1_25_4.md`](DESIGN_DECISIONS_v1_25_4.md)).

---

## 1. Reference-Data Boundary, Token Resolution, & Unsupervised Biophysical Sidecar Atlas (`S1`–`S5`)

### 1.1 Read-Only Reference Database & miRBase Nomenclature Resolution
Operator-built reference tables (`data/reference.sqlite`, opened exclusively with `PRAGMA query_only = ON` and verified via lossless IEEE-754 `float.hex()` SHA-256 content signatures across all 7 reference tables) separate physical 3'UTR intervals (`target_physical_site`, unit steric capacity `1`) from mature-guide-specific biochemical affinities (`target_guide_binding_site`, storing $\ln K_D$ from McGeary et al., *Science* 2019 alongside TargetScanHuman 8.0 nonlinear isoform-weighted `AIR` and `WCS` from Agarwal et al., *eLife* 2015).

Input small-RNA, **AQ-seq**, microarray, or empirical **AGO2-IP** identifiers are resolved deterministically by `mirage_core/mirna_token_resolver.py`:
1. QC/spike-in/rRNA/tRNA/adapter rows are excluded *before* biological denominator normalization.
2. Composite slash/semicolon tokens (`let-7a/let-7c`) are split equally across resolved mature human guides.
3. miRBase v23.1 precursor-locus-infixed mature labels (`hsa-miR-1-2-3p -> hsa-miR-1-3p`, `hsa-let-7a-1-5p -> hsa-let-7a-5p`) and single-arm-verified stem suffixes (`hsa-miR-107-3p -> hsa-miR-107`, `hsa-miR-217-5p -> hsa-miR-217`) resolve unambiguously without guessing ambiguous dual-arm stems.

### 1.2 Zero-Pickle Unsupervised Biophysical Sidecar (`mirage_biophysical_atlas_v1_25_4.npz`)
To keep `data/reference.sqlite` (`120,676` family-level conserved physical MREs in `target_binding_site`; `228,049` mature-guide-resolved rows in `target_guide_binding_site`, of which `225,953` carry canonical `8mer`/`7mer-m8`/`7mer-A1` context & $\ln K_D$ pairs) 100% byte-for-byte immutable while eliminating static sequence confounders, MiRAGE packages a `248,108`-byte (`< 250 KB`) `allow_pickle=False` `.npz` sidecar built with **zero perturbation RNA-seq training labels** (`perturbationRnaSeqLabelsUsed = 0`):

- **`S1` (Conservation-Deficit 3'UTR Seed Sponge)**: Row-stochastic human 3'UTR dinucleotide Markov transition probabilities ($\sum_j P_{ij} = 1$, stationary $\pi P = \pi$) estimate expected cytoplasmic non-conserved 7mer seed demand across `2,064` seeds per guide, subtracting already-enumerated conserved TargetScan 3'UTR sites so conserved MREs are never double-counted. True longest spliced coding 3'UTR lengths $L_{\mathrm{UTR},g}$ (`18,984` human coding genes from `hg38_refFlat.txt.gz`, clamped reference mean $L_{\mathrm{ref}} = 2507.4\text{ nt}$) normalize per-sample sponge capacity around $L_{\mathrm{ref}}$.
- **`S2` (Cytoplasmic Molarity & Empirical-Bayes Cell-Line Stoichiometry `L9`)**: Converts dimensionless free-guide fractions into cytoplasmic free-AGO2 concentrations ($\mathrm{pM}$) and, under `stoichiometryMode = "lineage_and_ago_mrna_calibrated"`, shrinks cell-line/tissue `AGO2:mRNA` stoichiometry priors (`HeLa`, `HEK293T`, `HepG2`, `K562`, HPA tissues) smoothly with sample mRNA `AGO1..4` and `TNRC6A` abundance via Empirical Bayes.
- **`S3` (Unsupervised $\ln K_D$-Orthogonal Tandem-APA Closed-Loop & Boundary-Distance Post-Binding Efficacy)**: Raw TargetScan `context_score` embeds biochemical seed affinity ($\ln K_D$, already governing Stage-1 physical occupancy $\theta$) alongside physical stop-codon / poly(A)-tail recruitment distance $d_{\mathrm{bound}}(s) = \min\!\left(u_{\mathrm{start}},\, \max(1, L_{\mathrm{UTR},g} - u_{\mathrm{end}})\right)$ and global closed-loop 3'UTR length $L_{\mathrm{UTR},g}$ (Grimson et al., 2007; Agarwal et al., 2015; McGeary et al., 2019). Canonical `v1.25.6` (`s3_mode = "closed_loop_boundary_apa_decay"`) fits the unsupervised 1D $\ln K_D$-orthogonal static decomposition within each canonical site type (`0` perturbation RNA-seq labels) and evaluates both PABPC1–eIF4G closed-loop effective length $\overline{\ln L}_{\mathrm{APA}}$ and dynamic boundary proximity $\overline{\ln d}_{\mathrm{APA}}$ across retaining Tandem-APA isoforms $(L_{\mathrm{UTR},p}, w_p)$ ($\lvert\rho(e^{\mathrm{orth}}, \ln K_D)\rvert = 0.00423 < 0.005$, $\rho(e^{\mathrm{orth}}, \ln d_{\mathrm{bound}}) = -0.4303$, $\rho(e^{\mathrm{orth}}, \ln L_{\mathrm{UTR}}) = -0.3089$, mean `== 0.550000`). Immutable historical modes (`paper_benchmark_v1_25_3`, `v1_25_2`, `v1_25_1`, `v1_25_0`, `v1_24_1`, `v1_24_0`, `v1_23_5`, `v1_23_4`, `v1_23`) remain separately preserved with strictly distinct configuration hashes (`10/10` distinct hashes, `0` preset aliasing).
- **`S4` (`166` Literature SLAM-seq Genes / `21,106`-Gene Provenance-Tiered Basal mRNA Half-Lives)**: Curated Herzog 2017 / Agarwal & Kelley 2022 human basal half-lives $\tau_{1/2,g}$ (`166` Tier-0 literature genes, `1,564` Tier-1 functional-class priors, `19,376` Tier-2 median fallbacks; zero MRE double-counting) for pre-steady-state turnover relaxation (`assayDurationHours`).
- **`S5` (`261`-TF / `1,688`-Edge Signed Direct Human Regulons & Seed-Verified Ensembl GRCh38 3'UTRs)**: Curated direct `CollecTRI` / `DoRothEA-A` / `TRRUST v2` signed edges (`excludeLineageSpecificTfEdges = True` by default on pan-tissue runs, cached with unmasked sparse `.npz` co-expression correlations), `79` canonical human Ensembl GRCh38 3'UTR sequences (`79/79` seed-verified), `967` precomputed `310.15 K` Turner (2004) / McCaskill local MRE opening energies $\Delta\Delta G_{\mathrm{open}}$, and `60` HeLa AGO2-RIP reference enrichment genes with `60/60` sequence-derived Ensembl GRCh38 full-length 3'UTR AU fractions (`0` constant `0.55` imputations).

---

## 2. Closed-System Single-Hamiltonian AGO2 Equilibrium & 3-Quantity Derepression Contract

### 2.1 Three-Stage Guide Loading & Apo-AGO2 Turnover
Given raw guide counts $R_m$, MiRAGE transforms guide supply according to measurement modality:
- **Standard Ligation Small-RNA-seq (`inputType = "ngs"`, `ago2LoadingMode = "calibrated"`)**: $w_m = b_{5'}(m)\, R_m^{0.72}$, combining human AGO2 MID-domain $5'$-nucleotide affinity ($b_{\mathrm{U}} = 1.00, b_{\mathrm{A}} = 0.94, b_{\mathrm{C}} = 0.62, b_{\mathrm{G}} = 0.58$; Frank et al., *Nature* 2010) with sublinear loading saturation.
- **4N-UMI Deduped `AQ-seq` (`inputType = "aqseq"`, `ago2LoadingMode = "5nt_linear"`)**: $w_m = b_{5'}(m)\, R_m^{1.0}$ (adapter-ligation compression removed by 4N UMI absolute quantification).
- **Empirical `AGO2-IP` (`inputType = "ago2_ip"`, `ago2LoadingMode = "linear"`)**: $w_m = R_m$ (composition measured directly inside loaded AGO2 while keeping total cellular AGO2 saturation fraction independent unless `observedCellularAgo2OccupancyFraction` is assayed). When post-transfection exposure is assayed via fixed-adapter TruSeq **total small-RNA** rather than `AGO2-IP` (`postPerturbationAgo2Ip.exposureAssayType = "total_small_rna"`), MiRAGE first removes T4 RNA ligase intramolecular-hairpin exclusion via the zero-parameter `310.15 K` Turner (2004) / McCaskill mature-guide unfolded openness $C_m^{\mathrm{deb}} = R_m / P_{\mathrm{open}}(s_m)$ and then applies $b_{5'}(m)\,(C_m^{\mathrm{deb}})^{0.72}$ saturable RISC chaperone loading.

Loaded cellular AGO2 capacity scales dynamically with apo-AGO2 proteasomal turnover ratio $\tau = 2.5$ (Smibert et al., 2013; Elkayam et al., 2017) when total guide supply expands or contracts.

### 2.2 Strictly Convex Grand Potential & Exact 1D Boltzmann Transfer Matrix
Let $u_c = \ln F_c^{\mathrm{free}}$ denote the log free concentration of guide equivalence class $c$, and let each steric/cooperative 3'UTR component on gene $g$ be decomposed into disjoint isoform subpopulations $(w_M, M)$. For fixed transcript quantities and positive guide totals, the inner equilibrium minimizes the strictly convex grand-canonical potential:

$$\Phi(\mathbf{u}) = \sum_c \left(e^{u_c} - F_c^{\mathrm{tot}} u_c + \sum_{s \in \mathcal{U}_c} m_s \ln(1 + K_s e^{u_c})\right) + \sum_{g, M} m_g w_M \ln Z_{g,M}(\mathbf{u})$$

where $\mathcal{U}_c$ includes isolated canonical sites, `0.35x K_a` 80S ribosome-swept transient CDS decoys (`cdsDecoyDemandFraction = 0.30`), and non-overlapping `S1` non-conserved 3'UTR seed sponges (`nonconservedSeedSpongeFraction = 0.25`). Within each multi-site component $M$, the 1D Boltzmann transfer matrix enforces **7-nt hard-core AGO2 footprint steric exclusion** ($d \le 7\text{ nt} \Rightarrow \omega(d) = 0$) and **smooth 8–35 nt Grimson–TNRC6 avidity** ($\omega(d) > 1$ for $8 \le d \le 35\text{ nt}$, plateauing at $13\text{–}26\text{ nt}$).

Site marginals $\theta_r = \partial \ln Z / \partial \ln z_r$, the globally symmetric positive-definite Hessian $H_{ab}(\mathbf{u}) = \partial^2 \Phi / \partial u_a \partial u_b \succ 0$, and exact adjacent empty-interior pair co-occupancies:

$$P_{\mathrm{adj}}(a,b)=\frac{L_a z_a\,\omega(g_{ab})\,z_b R_b}{Z_{g,M}}\leq \min(\theta_a,\theta_b).$$

Here $L_a$ and $R_b$ sum the allowed configurations outside the pair conditioned on occupation of the corresponding end site, including the interaction with the nearest occupied neighbor. Both equal one in a two-site system. Omitting either factor in a longer chain drops configurations. The Hessian result applies to the fixed-transcript inner solve. An outer iteration that changes transcript totals requires its own convergence check.

Under optional sensitivity probe `L8` (`localAccessibilityMode = "ribosome_and_structure_shielded"`), statistical weights $z_r$ are modulated by a **strictly zero-free-parameter** physical accessibility multiplier combining the `1–21 nt` 80S termination-codon footprint shadow (Grimson et al., 2007; flat `1.0` beyond `21 nt`, with zero heuristic central-UTR parabola) with the exact `310.15 K` Turner (2004) / McCaskill partition-function stem-opening Boltzmann factor $1 / (1 + \exp(\Delta\Delta G_{\mathrm{open}} / RT))$ ($RT = 0.6163\text{ kcal mol}^{-1}$) computed over $\pm 40\text{ nt}$ flanking UTR windows (`967` sites precomputed in the sidecar, live O($L^3$) McCaskill dynamic programming on user-supplied UTR FASTAs).

### 2.3 Coupled Steady-State Survival, Synthesis-Ceiling Calibration, & 3-Quantity Derepression Contract
In the baseline state (**Data A**), multiplicative preparation factor $R_g = T_g^{(0)} / T_g^{\mathrm{match}(A)}$ anchors post-equilibrium expression to observed baseline TPM $T_g^{(0)}$ while recording physical baseline survival $S_g^{(A)} \in (0, 1]$ and post-transcriptional repression headroom $H_g^{(A)} = -\log_2 S_g^{(A)} \ge 0$. Under coupled steady-state kinetics (`coupled_steady_state_kinetic`), perturbed transcript concentration updates self-consistently as $m_g^{(B)} = m_g^{(0)} S_g(\boldsymbol{\theta}^{(B)})$, yielding raw regulatory shift $\Delta\log_2 S_g = \log_2(S_g^{(B)} / S_g^{(A)})$.

The default calibration is empirical. Let $x$ denote the raw net post-transcriptional log change, $d$ its perturbed-guide component and $i$ its endogenous displacement component. The multiplier for a nonzero pair is

$$g=\frac{1.84\,|d|+g_i|i|}{|d|+|i|},\qquad y_{\rm pre}=g x.$$

The default $g_i$ is 2.25 at the reference stoichiometry. When both components are absent, the target class determines the fallback gain. The common multiplier preserves the net sign as opposing components cancel. A soft cap limits strong negative effects, and a rate-derived ceiling limits positive effects to $\log_2[1+g_i(2^{H_{\rm raw}}-1)]$ with $H_{\rm raw}=-\log_2 S_A$ in the model's numerical range. TF effects are added after this transformation. Calibration does not measure a cellular rate constant.

1. **Physical AGO2-Eviction Amplitude (`calibrated_ago2_eviction_log2fc`)**: Primary sort key for non-target (`MRE_pert = 0`) upward hijack triage, equal to calibrated endogenous displacement $\hat{C}_g + \hat{O}_g + \hat{N}_g^{\mathrm{evict}}$ excluding direct repression and secondary TF cascades.
2. **Regularized Brake-Release Gauge (`fractional_derepression_eta`, $\eta_g^{\mathrm{hijack}} \in [0, 1]$)**: Fraction of basal endogenous repression headroom released by AGO2 eviction with smooth knee $\kappa = 0.15\text{ log}_2\mathrm{FC}$, displayed in the Web UI strictly as a mechanistic gauge when $H_g^{(A)} \ge 0.25\text{ log}_2\mathrm{FC}$.
3. **Standardized Hijack Specificity (`competition_hijack_z_score`, $Z_{\mathrm{hijack}}$)**: Within-perturbation Z-score across expressed non-target genes, accompanied by an explicit Tug-of-War cancellation flag (`antagonistic_direct_vs_eviction_cancellation`) whenever direct repression ($\hat{D}_g \le -0.08$) and endogenous AGO2 eviction ($E_g \ge +0.10$) oppose each other on the same transcript.

---

## 3. Five-Channel Counterfactual Attribution, Certified Isoform/APA Bounds, & $2^3=8$ Shapley Rewiring

### 3.1 Additive decomposition of calibrated effects
Apply a common scale equal to the capped post-transcriptional change divided by $x$, using $g$ for exact cancellation. Preserve the TF channel and assign any closure remainder to the nonlinear term before export rounding. The additive identity is a consistency check for a model-based decomposition. It does not establish experimental causality.

$$\hat{y}_g = \hat{\Delta}_{g,\mathrm{perturbed}} + \hat{\Delta}_{g,\mathrm{sibling}} + \hat{\Delta}_{g,\mathrm{other}} + \hat{\Delta}_{g,\mathrm{nonlinear}} + \hat{\Delta}_{g,\mathrm{TF}}$$

#### Relaxation at a specified time

Write $y_\infty$ for the primary steady log ratio, $S_A$ for the baseline survival and $h>0$ for the basal half-life in hours. With $S_B=\min(1,S_A 2^{y_\infty})$ and $k_0=\ln 2/h$, the primary log ratio is

$$y(t)=\log_2[1+(2^{y_\infty}-1)(1-\exp(-k_0 t/S_B))].$$

At exact net cancellation the limiting primary multiplier is $1-\exp(-k_0 t/S_A)$. This retains opposing channel contributions. The delayed TF term is a separate model assumption. Both contributions vanish at zero time. Omitting the time selects steady state.

Given only a steady interval, the scenario-specific $S_B$ is generally unknown. Bound the relaxation fraction by $[1-\exp(-k_0 t),1]$ and evaluate the monotone extreme for each sign. Where the TF component is available only by difference, bound it by subtracting the primary interval from the total interval before applying the TF time weight. This loses covariance and can widen intervals. Auxiliary intervals without the necessary primary information are withheld. These envelopes only cover evaluated scenarios. An interval crossing a threshold cannot by itself certify that a configuration actually crosses it.

### 3.2 Certified Joint `(3'UTR Isoform, Affinity)` Bounds & Exact APA Witness RT-qPCR
When transcript isoform shares (`tandem_apa` or `ale`) or site affinities are uncertain, MiRAGE certifies outer and constructively achieved $[\min, \max]$ $\log_2\mathrm{FC}$ intervals via Charnes–Cooper linear-fractional programming, 1D Krawczyk interval branch-and-bound, and rank-1 Woodbury coupled equilibrium snaps. Whenever unmeasured distal tandem-APA shortening causes a sign flip or `1.5x` threshold crossing, `design_apa_witness_qpcr_assay` solves the exact survival-space critical distal usage fraction:

$$\psi_g^* = \frac{2^{y_{\mathrm{thr}}} - 2^{y_{\mathrm{short}}}}{2^{y_{\mathrm{long}}} - 2^{y_{\mathrm{short}}}}, \qquad \Delta C_t^* = -\log_2 \psi_g^*$$

and designs SantaLucia (1998) / Owczarzy (2004) $T_m$-matched proximal-common vs distal-extended MRE-free RT-qPCR primer pairs.

### 3.3 Exact $2^3 = 8$ Shapley Cell-State Competition Rewiring (`compare_cell_states`)
To explain why an identical miRNA perturbation produces different—or sign-inverted—responses across two cell states $A$ and $B$, MiRAGE restricts evaluation strictly to co-expressed genes ($\mathrm{TPM}_g \ge \tau$ in both states) and solves all $2^3 = 8$ vertices of the counterfactual equilibrium cube over endogenous miRNome composition ($M$), background mRNA sponge pool ($T$), and Empirical-Bayes stoichiometry ratio ($R$), yielding exact Shapley attributions with zero additivity residual:

$$\hat{y}_g(B) - \hat{y}_g(A) = \phi_g^{(M)} + \phi_g^{(T)} + \phi_g^{(R)}$$

---

### 3.4 Numerical and statistical checks in v1.25.6

The finite-state regression uses 360 synthetic configurations of two to eight sites, spanning three steric settings. It enumerates occupancy masks and compares log partition functions, occupancies, covariances and adjacent co-occupancies with the transfer matrix. The test shares the configured pair interaction law. This verifies summation and marginalization under that law, while its biological calibration remains an empirical question.

For the 28 acute development contrasts, define $S_j$ as the union of treated and comparator accessions for contrast $j$. The calibration refit for held-out $j$ uses only $k$ with $S_j \cap S_k=\varnothing$. Identical training sets reuse a fit within the same replay. These folds remain dependent and the globally selected modeling choices still reflect development on this series.

The v1.25.6 calibration audit uses the same scored genes (baseline TPM ≥ 1) in fitting and evaluation. Each contrast has equal weight. Let $w_{jg}$ denote baseline TPM normalized over those genes and $a_{jg}(d,i)$ the capped log response. The audit minimizes the mean across training contrasts of their within-contrast mean squared residuals, using the prediction

$$a_{jg}(d,i)-\log_2\sum_h w_{jh}2^{a_{jh}(d,i)}.$$

A bounded Gauss–Newton fit starts at $(1,1)$ and uses $d\in[0.8,3.2]$, $i\in[0.8,3.5]$. A local fit need not identify both gains uniquely. The fixed-gain audit applies the same closure. These exploratory refits do not change the released gains $(1.84,2.25)$. Shared library IDs are excluded by checking the identities of the training contrasts in each fold.

For the residual check, $z_b$ denotes the mean of $n_b$ within-batch replicate correlations, $N=\sum_b n_b$ and $T=\sum_b n_b z_b/N$. The sign distribution flips whole contributions $n_b z_b/N$. The delete-one estimates $(NT-n_b z_b)/(N-n_b)$ estimate the variability of the same statistic. This is conditional on fixed predictions and assumes batch sign symmetry. The eight-block result is exploratory.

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
