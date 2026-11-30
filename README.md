# MiRAGE:MicroRNA and RNA matching Algorithm for Global transcriptome evaluator (v1.17.0)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21832889.svg)](https://doi.org/10.5281/zenodo.21832889)

**MiRAGE v1.17.0** is an intracellular AGO2-RISC stoichiometry, isoform-resolved 3'UTR steric competition (tandem APA, owner-keyed sequence-verified alternative last exon with canonical site-type reclassification, physical MRE deduplication separated from joint `(site_affinity, utr_isoform_share)` multi-site bounds, multiplexed per-gene exact Cartesian enumeration under uncoupled modes, fixed-free-concentration Charnes–Cooper linear-fractional bounds, exact calibrated kinetic survival-ratio linear programming, and coupled target-depletion 1D Moore/Krawczyk interval branch-and-bound bounds + differential saddle search with standalone non-inheriting public-payload witness verification across arbitrary unknown-UTR gene counts and `siteAffinityOverrides` under baseline-calibrated isoform-resolved transcript-subpopulation survival summation $M_g^{(B)} = \sum_c M_{g,c}^{(A)} S_{g,c}^{(B)}/S_{g,c}^{(A)}$), guide-resolved biochemical $K_D$ competitive equilibrium, capacity-feasible isolated counterfactual channel attribution with scope-exact `(targetGene, perturbedMirna, transcriptId, site, guide)` mediation concordance verification, unified Step 1/Step 2 configuration & per-gene isoform resolver across all endpoints (`no_change -> 0.0` identically across all setting overrides and external comparators, symmetric `(0, 1]` measured AGO2-IP cellular occupancy, per-library normalized biological replicates vs technical pools, and batch scans), three-stage empirical-domain-gated (`dose -> loaded share -> site occupancy -> RNA`) unseen-unique-dose held-out-validated experimental dose calibration unified on `realizedLoadedAgo2SharePct`, 3-stage perturbation operator (`total_mature_mirna`, `ago2_loaded_guide`, `target_accessible_guide`), sequence-consolidated and physically deduplicated mass-conserving 5' isomiR with joint UTR-and-affinity sign-robustness certification, exploratory secondary transcriptional cascade, and SE-subspace-isolated 4-level SVD rank-identifiability-checked competitive seed-family inference transcriptome simulator. It normalizes human miRNA expression profiles to TargetScanHuman 8.0's canonical miRBase IDs, recovers exact nonlinear TargetScan affected isoform ratios ($\text{AIR} = \operatorname{expm1}(\text{WCS}\ln 2)/\operatorname{expm1}(\text{CS}\ln 2)$), preserves distinct biochemical $K_D$ affinities for mature guides within the same seed family (`target_guide_binding_site` competing on `target_physical_site`), calibrates human AGO2 MID-domain 5'-nucleotide loading affinity symmetrically for pre-loading inputs while bypassing loading calibration for already-loaded `ago2_ip` inputs, solves finite-AGO2 target occupancy via both 1-to-1 Stable Deferred Acceptance (`stable_da`) and explicit 3-switch (`loading_competition`, `target_depletion`, `site_overlap_mode`) mass-action modes (`continuous_langmuir`, `loading_competition_only`, `target_depletion_only`, `no_competition`) with selectable post-binding mRNA conversion formulas (`additive_log_efficacy`, `steady_state_kinetic_rate`, `coupled_steady_state_kinetic` calibrated to reproduce measured baseline $M_A$ and independently verifying both AGO2 mass conservation and mRNA steady-state residuals, and `multiplicative_destabilization`), post-binding efficacy controls (`context_scaled` vs `uniform_constant`), target-annotation and site-level masking (`maskedTargetMirnas`, `maskedSiteKeys`), and close-site regimes (`none`, `ago2_footprint_steric`, `proximate_cooperative`), enforces 3-token WAL snapshot hash isolation (`mirage_refdb_v4`), and evaluates bidirectional transcriptome shifts (**Data A** vs **Data B**) alongside experimental validation candidates.

The **v1.17.0 Research Interface** provides a clean, zero-dependency, CSP-hardened interface featuring:
- **Separated `utr_only_*` vs Primary Joint `(UTR, affinity)` `isoform_*` Bounds & Exact Uncoupled Per-Gene Cartesian Enumeration**: Propagates joint `(utr_isoform_share, site_affinity)` uncertainty into primary `isoform_sign_status`, `isoform_direction_robust`, and `isoform_candidate_1_5x_status` across both `run_option_mirna_perturbation` and `run_option_isomir` (separating `utr_only_*` conditional diagnostics), enumerates every within-gene mixed site-affinity state exactly under uncoupled modes (`exact_uncoupled_per_gene_affinity_cartesian`), and merges user-fixed `siteAffinityOverrides` + `utrIsoformProfiles` into complete non-inheriting `reproduciblePayloadOverrides` verified via public API replay (`<= 1e-8`)
- **Three-Stage Supported Empirical Dose-Domain Gating & Held-Out Inverse Dose Intervals**: Records per-stage empirical ranges (`stageDomains`) and gates `validatedEmpiricalDomain`, `experimentalConcentrationNm`, and `recommendedExperimentalConcentrationNm` strictly on `threeStageSupportedRnaDomain` (where loading, `[0, 1]` site occupancy, and RNA response are all measured, preventing loading-only high-dose points from expanding RNA-validated concentrations) while reporting held-out inverse concentration MAE and 95% PI coverage
- **Unified SVD Rank-Revealing Design Matrix, Paired-Donor Resampling, `np.nan` Missingness Mask, Single-Pass Perturbation Resolver, & Scope-Exact Mediation**: Uses shared SVD rank truncation across DE estimation and wild/paired bootstrap (invariant to constant batch columns, `0` false hits on identical paired donors, `np.nan` missingness without `0.0` imputation), resolves perturbations once across MiRAGE and `miRBooking` (`no_change -> 0.0`, `down_0_1x -> 0.1x`, provenance-valid opposite-sign outputs scored without censoring), collapses technical replicates per biological unit with a locked pre-registered panel denominator, and requires exact `(targetGene, perturbedMirna, transcriptId, site, guide)` identity + biological-unit SEs in `verify_specific_mediation_pathway`
- **Honest Whole-Transcriptome & Candidate SVG Visualizations + Validation Maturity Tiers**: Separates `validated_core`, `mechanistic_post_hoc`, and `exploratory_unvalidated` alongside dual-panel whole-transcriptome `log2FC` density + candidate scatter SVGs

## Task-Specific Model Roles & Empirical Validation Scope

MiRAGE is designed as a **mechanism-switching hypothesis workbench** rather than a single monolithic black box claimed to dominate every ranking metric simultaneously:

- **Acute Upregulated Candidate Discovery (`loading_competition_only`, GUI preset `upregulation_top20_loading_only`)**: Recommended when prioritizing genes derepressed via finite-AGO2 loading competition after acute miRNA mimic transfection (`Up Hits@20 = 1.71`, `Up AP = 0.0373`, `Up ROC-AUC = 0.6214` across the 28 strict-LOO McGeary HeLa/HEK293FT transfections; LOO-rebuilt bootstrap `Hits@20` delta vs `Endogenous_Calibrated_Linear_TS` 95% CI `[+0.106, +1.25]`).
- **Direct On-Target Repression Ranking (`target_depletion_only`, GUI preset `direct_repression_depletion_only`, & TargetScan baselines)**: Recommended when ranking direct repression targets of the perturbed guide without loading-redistribution counter-shifts (`Down ROC-AUC = 0.6400`, `Down AP = 0.1808`, `Down P@20 = 51.30%`).
- **Full Coupled Mechanism Reference & Sensitivity Analysis (`continuous_langmuir`, GUI preset `paper_benchmark_v1_17`)**: Integrates loading competition and target-depletion sequestration simultaneously for 5-channel counterfactual attribution, discordant-arm prospective experimental design, and joint `(3'UTR isoform, site affinity)` sign/threshold sensitivity auditing (`Bidir ROC-AUC = 0.6440`, `Up ROC-AUC = 0.6204`, `Up Hits@20 = 1.18` vs `0.6193` / `1.11` for `Endogenous_Calibrated_Linear_TS`; coupled LOO-rebuilt bootstrap `Up ROC-AUC` delta 95% CI `[-0.0036, +0.0085]` crosses zero, so uniform predictive superiority of the full coupled model is intentionally **not** claimed).
- **Current Empirical Evidence vs Optional External Validation Hooks**: Bundled benchmark evaluation covers 28 acute single-miRNA transfections (strict LOO on GSE140217/GSE140218), 7 external chronic KO/KD datasets (exploratory steady-state regime), and `miR-411` `5' isomiR` selectivity. Hooks for mock-controlled multi-replicate prospective cohorts (`--external-mock-validation-manifest`), provenance-verified external `major-lab/mirbooking` runs (`--mirbooking-gene-lfc-dir` / `--mirbooking-native-dir`), 3-stage wet-lab dose series, and 4-condition reporter/knockout mediation assays enforce strict identifiability and concordance gates when user data are supplied, and report `not_executed` / `exploratory_proxy` when absent.

This repository contains the public research software of MiRAGE, including source code, documentation, synthetic examples, and tests. It does not contain production reference downloads, SQLite databases, the HCT116 FASTQ, user uploads, analysis states, or generated results. Operation as a public service remains subject to the data-use, privacy, security, and deployment requirements described in `DEPLOYMENT_LEGAL_CHECKLIST.md`.

## Files

- `public/index.html`: web UI for miRNA upload and result display
- `server/app.py`: HTTP server and API bridge
- `server/analysis.py`: ranking, matching, and TPM correction engine
- `sql/schema.sql`: SQLite schema
- `scripts/init_db.py`: database initializer
- `scripts/fetch_reference_data.py`: miRBase-ID/TargetScanHuman 8.0 importer with MirGeneDB input compatibility
- `scripts/import_hpa_expression.py`: HPA normal/cancer mRNA expression importer
- `scripts/build_reference_db.py`: production DB build wrapper
- `scripts/run_benchmark_evaluation.py`: portable CLI benchmark evaluator (`--bench-dir` / `--db`, zero bundled third-party datasets; supports per-replicate raw count matrices via `--hela-replicate-matrix` / `--hek-replicate-matrix`, frozen external blind validation manifests via `--external-mock-validation-manifest`, official `major-lab/mirbooking` 6-column TSVs via `--mirbooking-native-dir`, and official TargetScan ranking tables via `--targetscan-official-dir`)
- `tests/fixtures/mirbooking_official_sample/`: synthetic sample TSV pair demonstrating the official `major-lab/mirbooking` steady-state output schema (`target_accession`, `target_quantity`, `mirna_accession`, `mirna_quantity`, `score`, `quantity`)
- `requirements.txt`: Python >= 3.10 dependency specification for clean-venv benchmark reproduction
- `CITATION.cff`: machine-readable citation metadata (`v1.17.0`)
- `SERVER_CONFIG.md`: server/IP/domain configuration notes
- `METHOD_DESIGN.md`: matching-theory method design and validation plan
- `THIRD_PARTY_DATA.md`: provider terms, data-ingestion boundary, and unresolved release gates
- `DEPLOYMENT_LEGAL_CHECKLIST.md`: requirements before operating a public data-processing service
- `PUBLICATION_GUIDE_JA.md`: Japanese release table and pre-publication IP checklist

## Local Demo

```bash
python3 scripts/init_db.py --reset --with-demo-data
python3 server/app.py --host 127.0.0.1 --port 8080
```

Open `http://127.0.0.1:8080` and click `デモ入力`. The local demo database and input are synthetic and contain no provider dataset. An HCT116 FASTQ is never exposed merely because a file exists; it requires an explicit operator opt-in described below.

## Production Reference DB

```bash
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms
```

This downloads:

- TargetScanHuman 8.0 family info (canonical miRBase IDs and mature sequences) and default context++ predictions
- MirGeneDB human mature miRNA FASTA, used only to recognize legacy names and read sequences: `https://mirgenedb.org/fasta/hsa?mat=1`
- Human Protein Atlas normal tissue consensus RNA and TCGA cancer RNA sample files

The generated database is `data/reference.sqlite`. The acknowledgement flag confirms that the operator, not MiRAGE, has reviewed the provider terms linked in `THIRD_PARTY_DATA.md`. Each downloaded file receives a local `.source.json` sidecar containing its official URL, SHA-256, byte size, and retrieval/observation time. Downloads, manifests, and the generated DB stay local and are excluded from Git.

To migrate an existing database without re-importing the large HPA expression tables, apply the schema and replace only the miRNA/TargetScan reference in one transaction:

```bash
python3 scripts/init_db.py --db data/reference.sqlite
python3 scripts/fetch_reference_data.py --db data/reference.sqlite --acknowledge-third-party-terms
```

Every reference build performs an integrity check before commit. It requires every canonical `hsa-*` miRBase ID to have a direct TargetScan family membership, every prediction family to have a membership, and at least one usable prediction. An existing database can be checked without rebuilding it:

```bash
python3 scripts/fetch_reference_data.py --db data/reference.sqlite --verify-only
```

The HPA cancer sample file is large, about 1.3 GB compressed, so the first build can take several minutes. The build streams this file to disk and scans it once for all configured cancer tissues. If a requested cancer tissue is not present in the HPA cancer file, that profile is skipped with a warning; currently `bone_marrow/cancer` is not available from this HPA cancer source.

HPA cancer RNA files use Ensembl IDs, so the importer maps them to Gene Symbols using the HPA normal consensus `Gene` to `Gene name` table and excludes unresolved Ensembl IDs. This keeps the mRNA expression table compatible with TargetScan Gene Symbol predictions.

## Run

```bash
MIRAGE_DB=/path/to/reference.sqlite \
MIRAGE_RESULTS=/path/to/results \
python3 server/app.py --host 127.0.0.1 --port 8080
```

For public deployment, run the Python server on `127.0.0.1` behind Nginx or another reverse proxy. Bind to `0.0.0.0` only for a temporary direct-access test on a protected network.

The server exposes:

- `GET /`: HTML UI
- `GET /api/config`: tissue list, seed-family metadata, and DB status
- `POST /api/stage-baseline-rna`: optional streaming upload for custom Control RNA-seq (`Gene Symbol, TPM` CSV/TSV/gz)
- `POST /api/analyze`: miRNA table or read-sequence JSON submission (supports optional custom Control RNA-seq)
- `POST /api/analyze-upload`: streaming table/FASTA/FASTQ/gzip/ZIP file submission
- `POST /api/options/mirna-perturbation` (alias `/api/options/mirna-amplification`): optional miRNA upregulation, mimic occupancy, or experimental modality perturbation (single-isoform, seed-family, or polycistronic cluster scope) using a prior `jobId`
- `POST /api/options/dose-response`: 5-point exogenous Mimic occupancy sweet-spot sweep (`5%`–`50%`) using a prior `jobId`
- `POST /api/options/reverse-mirage`: Reverse MiRAGE Master Driver miRNA inference from an observed Treatment/Disease RNA-seq profile using a prior `jobId`
- `POST /api/options/isomir`: optional 5' isomiR scenario analysis using a prior `jobId`
- `GET /api/results/{job_id}/{file}.csv`: result downloads

## Input Format

CSV or TSV with two columns is accepted. Headers are optional.

```csv
miRNA,expression
hsa-let-7a-5p,42
hsa-miR-22-5p,31
```

Recognized value columns include `expression`, `count`, `counts`, `reads`, `rpm`, `tpm`, `signal`, and `intensity`.

Table identifiers must resolve to a human miRBase ID in the TargetScan family file. Unknown and non-human identifiers are skipped with a warning so non-miRBase names cannot leak into model state or output files.

Read-sequence inputs are also accepted and are converted to canonical miRBase IDs before ranking:

- FASTA: `.fa`, `.fasta`, `.fna`
- FASTQ: `.fastq`, `.fq`
- gzip-compressed FASTA/FASTQ: `.gz`
- Reads archive: `.zip`, including MirGeneDB `hsa-reads.zip` style archives with FASTA records such as `>rank-count`

Sequence matching uses the miRBase sequences distributed with TargetScan. MirGeneDB mature sequences are retained in a separate compatibility map when they resolve by canonical name, exact sequence, or a 3'-length-only prefix match. MirGeneDB identifiers are aliases, never output canonicals. If one legacy name or sequence maps to multiple miRBase IDs, its count is split equally and reported in the analysis warnings. Unmapped reads are also reported.

Browser-selected files are streamed to the server instead of being loaded into browser or application memory. The server writes each upload to a process-owned temporary file, parses it as a stream, and deletes the raw file in a `finally` block after either successful analysis or an error. The default raw upload limit is 8 GiB and can be changed with `MIRAGE_MAX_UPLOAD_BYTES`. gzip FASTQ and ZIP archives containing FASTA or FASTQ members are parsed without extracting archive members to disk.

Non-demo analysis is rejected unless the user confirms that they are authorized to process the input and that it contains no prohibited patient-identifiable, controlled-access, or confidential data. User-uploaded raw files are not retained, but derived miRBase-normalized counts and result files remain available under the analysis job because they are required for optional analyses and CSV downloads. The prototype has no authentication or automatic result expiry, so it must not be used as a public sensitive-data service; see `DEPLOYMENT_LEGAL_CHECKLIST.md`.

`data/demo/HCT116_miRNA.fastq` is not part of the public source and is disabled by default even when present locally. After documenting the provenance and applicable SRA/study terms, a local operator can opt in explicitly:

```bash
export MIRAGE_ENABLE_HCT116_DEMO=1
```

Trusted local workflows may alternatively submit an existing server-side file path:

```bash
export MIRAGE_ALLOW_SERVER_PATH=1
export MIRAGE_INPUT_ROOTS=/path/to/trusted/input/files
python3 server/app.py --host 127.0.0.1 --port 8080
```

Keep server-side path input disabled on public deployments unless the allowed input root is a tightly controlled, non-public directory.

## Attribution

MiRAGE uses TargetScanHuman 8.0 miRNA-target predictions. Cite the appropriate TargetScan publication(s) when using results from this tool. The web interface displays this attribution and links to TargetScan's citation guidance.

Tissue-specific mRNA expression data are derived from the Human Protein Atlas. Follow its licence and citation guidance, including applicable terms for incorporated third-party sources such as TCGA.

TargetScan and HPA files are acquired at database-build time from official URLs; they are not bundled with the MIT source and are not fetched from a live API during a user's analysis. TargetScan records are held in separate database tables from the MiRAGE matching implementation. Raw context++ scores and percentiles remain in the local database and are not written to standard result downloads. PCT is not imported by this implementation.

## Citation

For general references to MiRAGE and its latest release, cite: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator*. Zenodo. https://doi.org/10.5281/zenodo.21832889

For analyses performed with version 1.17.0, cite: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.17.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21832889 (or the release-specific Zenodo version DOI listed on the Zenodo record page; for legacy Version 0.1.0, see https://doi.org/10.5281/zenodo.21832890).

## License

MiRAGE source code is released under the MIT License. Third-party datasets and user inputs/results are not covered by that software license and remain subject to their providers' or owners' terms. See `THIRD_PARTY_DATA.md` before building a production database.

## Result Files

- `data_a.csv`: baseline Data A (in TPM, normalized to $10^6$), gene-specific correction parameter `correction_R`, matched-state TPM, and molecule accounting
- `match_pairs.csv`: 1-to-1 molecule matching trace with `miRNA_rank`, `mRNA_molecule_rank`, `mRNA_expression_rank`, `TargetScan_family`, `TargetScan_site_count`, `TargetScan_candidate_rank`, `Representative_Transcript_ID`, `TargetScan_site_types`, `TargetScan_utr_span`, and `Isoform_usage_ratio`; no raw context++ values
- `normalized_mirna.csv`: miRBase-normalized miRNA input (`raw_input_expression` and Ago2-calibrated `input_expression`), virtual molecule counts, Ago2-active molecule counts, matched RISC molecule counts, TargetScan family, `db_target_count`, `expressed_target_count`, and `target_coverage_status` (`predicted_with_expressed_targets`, `predicted_targets_unexpressed`, `db_unindexed_family`, or `no_seed_family`)
- `matching_diagnostics.csv`: matching-system diagnostics, including proposals, rejections, saturated genes, and blocking-pair check counts
- `data_attribution.csv`: per-job provider, source, role, terms/citation URL, and licence scope

During preparation (basic analysis), MiRAGE computes raw post-matching TPM (`matched_state_tpm`) and derives the multiplicative gene-wise correction parameter `correction_R = baseline_tpm / matched_state_tpm`, storing `correctionR` and **Data A** (`dataA_tpm`) in `analysis_state.json`. Note that **Data A** reconstructs `baseline_tpm` by algebraic calibration identity; scientific prediction accuracy is evaluated strictly on out-of-sample perturbed **Data B** under held-fixed `correction_R`. Furthermore, because TargetScanHuman 8.0's `default_predictions` covers conserved seed families (`219` families / `370` human mature miRNAs out of `2,606` miRBase human mature IDs), MiRAGE explicitly distinguishes DB-unindexed miRNAs (`db_unindexed_family`) from predicted miRNAs whose targets are unexpressed in the sample (`predicted_targets_unexpressed`).

## Optional Analyses

Jobs created under older state schemas without `correctionR` or miRBase canonical keys are rejected cleanly; run the basic analysis again to generate a current state.

### Option 1: Target miRNA Perturbation (Fold Multiplier, Exogenous Pool Weight Share, & Locus/Family Scope)

Choose a miRBase miRNA and one of the preset perturbation modes:

- **Fold Upregulation**: `up_10x` (`×10`), `up_100x` (`×100`), `up_1000x` (`×1000`). If the selected miRNA was absent in the input profile, the lowest positive input miRNA expression is used as the baseline.
- **Exogenous Mimic Specified Pool Weight Share**: `mimic_5pct` (`5%`), `mimic_10pct` (`10%`), `mimic_15pct` (`15%`), `mimic_25pct` (`25%`), `mimic_35pct` (`35%`), `mimic_50pct` (`50%`). Adds exogenous calibrated weight $\Delta W = \frac{p}{1 - p} W_{\text{endogenous}}$ identically in single-run mode and the 5-point dose-response curve, and reports three distinct share metrics: specified pool weight share, realized active Ago2 stream share, and realized target-matched RISC share (without assuming a fixed conversion to culture medium `nM` concentration).
- **Downregulation**: `down_0_1x` (`×1/10`), `down_0_01x` (`×1/100`), `down_0_001x` (`×1/1000`), `down_ko` (`×0 [KO]`). If the selected miRNA was already zero in the input profile, its expression remains `0`.
- **Experimental Modality Presets (3-Stage Perturbation Operator)**: Stage-1 mature-RNA operators `crispr_ko` (single-locus hairpin deletion: deletes only the targeted chromosomal locus's `-5p`/`-3p` arms, leaves other chromosomal loci's unique arms untouched, and attenuates multi-locus shared mature arms by `1 / K_loci` or user-supplied `locusShare`), `crispr_all_loci_ko`, and `cluster_ko` / `cluster_oe`; Stage-2 AGO2-loaded guide operators `antagomir_degradation` (pan-seed-family 98% guide degradation freeing AGO2) and `lentiviral_oe` (12% exogenous weight share + Stage-2 TF cascade); and Stage-3 target-accessible steric blockers `lna_antagomir` (pan-seed-family 98% steric blocking with AGO2 loading preserved) and `tough_decoy` (pan-seed-family 95% steric blocking + Stage-2 TF cascade).
- **Seed-Family Simultaneous Perturbation (`perturbFamily`)**: optional checkbox to perturb all human miRNAs sharing the selected TargetScan seed family simultaneously.
- **Mimic Dose-Response Sweet-Spot Curve (`POST /api/options/dose-response`)**: 5-point exogenous pool weight share sweep (`5%, 15%, 25%, 35%, 50%`) using the exact same mathematical engine as single-run perturbation, reporting unbiased `medianAllDirectFoldDrop`, `meanDirectFoldDrop`, `repressedDirectTargetFractionPct`, and `medianNonTargetAbsLog2FC` across **all expressed direct targets**. Single-run exogenous perturbations also report `[5%–50%]` `doseRangeStability` (`dose_sign_consistent`, `dose_top20_stable`). When the selected miRNA lacks TargetScan predictions in the reference DB (`db_unindexed_family`), has zero expressed targets in the sample (`predicted_targets_unexpressed`), or produces no positive on-target repression across `5%–50%`, `recommendedSweetSpot` returns `null` (`recommendationStatus = "indeterminate_*"`) rather than defaulting to `5%`.
- **Stoichiometry Sensitivity & Discretization Convergence (`POST /api/options/stoichiometry-sensitivity`)**: decouples biological `miRNA:mRNA` stoichiometry ratio (`stoichiometryRatio` $\rho = N_{\text{miRNA}} / N_{\text{mRNA}}$) from discretization resolution ($N_{\text{mRNA}}$), reporting both fixed-ratio convergence (`fixedRatioConvergence`) and fixed-resolution ratio sensitivity (`stoichiometryRatioSweep`) alongside Top-20 overlap, Spearman rank correlation, effect-size range, and `stoichiometryRobustTargets`.
- **Reverse MiRAGE Competitive Seed-Family Enrichment & Scale-Aware Inference (`POST /api/options/reverse-mirage`)**: evaluates candidate `seed_family` target enrichment (`enrichment_rank`, `within_profile_enrichment_q_value`) separately from sample/population statistical significance (`analytic_q_value`, `population_z_score`, returning `NA` on single-table inputs without `lfcSE` or replicates, propagating absolute `lfcSE` across $\rho \in \{0.0, 0.01, 0.05\}$ on summary inputs, and comparing multi-replicate designs against Wu & Smyth 2012 `limma::camera` under selectable `donor_population_mean` vs `treated_biosample_mean` estimands).

MiRAGE re-ranks the perturbed virtual miRNA population (preserving bit-for-bit Ago2 weight invariance on all unperturbed miRNAs and reporting `perturbationRealization` to distinguish model-zero compositional ceilings from biological non-response), re-runs matching against the original mRNA background using the same order-invariant random seed, decomposes per-gene repression changes via potential-outcomes counterfactual channels (`perturbed_mirna_log2fc`, `sibling_family_log2fc`, `other_mirnas_log2fc`, `nonlinear_interaction_log2fc`, plus Stage-2 `tf_cascade_log2fc`) alongside physical bound-AGO2 shifts (`delta_bound_ago2_*`), and applies the preparation-state correction parameter `correction_R` to obtain **Data B** (in TPM). Every option run mints a unique `optionRunId` and provenance JSON (`provenance_{option}_{optionRunId}.json`) so sequential runs never overwrite saved download links:

- `perturbation_{mirna}[_{locus}][_family]_{effect}[_tf-{mode}]_{optionRunId}_changed_1_5x.csv`: non-duplicated gene set altered by at least `1.5x` between Data A and Data B
- `perturbation_{mirna}[_{locus}][_family]_{effect}[_tf-{mode}]_{optionRunId}_changed_2_0x.csv`: non-duplicated gene set altered by at least `2.0x` between Data A and Data B
- `perturbation_{mirna}[_{locus}][_family]_{effect}[_tf-{mode}]_{optionRunId}_data_b.csv`: full transcriptome Data B vs Data A TPM table with 4-channel causal repression contributions and transcript provenance

### Option 2: Same-Precursor 5' isomiR Cleavage-Shift & Target Rewiring

Choose an original miRBase mature miRNA and a sequence-verified 5' cleavage isomiR (`isomirA`, with optional second cleavage variant `isomirB`) derived from the **same precursor arm** (`32` indexed isoforms across `16` human precursor arms in TargetScanHuman 8.0 `default_predictions`, verified by exact $\pm 1\text{–}3\text{ nt}$ 5'-end mature sequence alignment and shifted `g2–g8` seed; unrelated miRNAs or opposite `-5p`/`-3p` arms are rejected). Each 5' isomiR is assigned `0-50%` in `10%` increments (combined `> 0%` and `<= 100%`), coupling any `5'-nt` (`U/A/C/G`) AGO2 MID-domain loading bias change with `g2–g8` seed target rewiring.

Three profiles are simulated (`coexist`, `no_original`, `no_isomir`). Using the `coexist` state's multiplicative correction parameter as reference, the two absence profiles are compared against it at `1.5x` and `2x`, classifying altered transcripts into `canonical_only_target`, `de_novo_isomir_target`, `shared_dual_target`, and `indirect_ago2_competition`.

## Matching System

The default matching mode is `stable_da`, an exact 1-to-1 molecule-level Gale-Shapley Deferred Acceptance system:

- **Dynamic 1-by-1 molecule ranking**: both virtual miRNA molecules and virtual mRNA molecules are ranked one molecule at a time by selecting the species with the highest remaining count, decrementing by one, and re-ranking—ensuring that even the most abundant miRNA or mRNA places its final molecule in the bottom rank tier.
- **Applicants**: the top Ago2/RISC-active fraction (default `50%`) of ranked virtual miRNA molecules.
- **Receivers**: individual ranked virtual mRNA molecules.
- **miRNA molecule preferences**: cumulative multi-site TargetScan `weighted context++ score` within each gene first, then individual mRNA molecule dynamic rank.
- **mRNA molecule priorities**: cumulative multi-site TargetScan `weighted context++ score` first, then individual miRNA molecule dynamic rank.

The one-pass sequential method remains available as `greedy` for comparison.

References for the matching-theory basis:

- Gale D, Shapley LS. College admissions and the stability of marriage. *American Mathematical Monthly* 1962. `https://www.jstor.org/stable/2312726`
- Hatfield JW, Milgrom PR. Matching with contracts. *American Economic Review* 2005. `https://doi.org/10.1257/0002828054825466`

## Model Note

1. Normalize reference tissue mRNA expression to $10^6$ TPM (`T0_tpm`), allocate integer virtual mRNA molecules, and rank them one molecule at a time.
2. Allocate virtual miRNA molecules, rank them one molecule at a time, and pass the top Ago2-active fraction (default `50%`) to matching.
3. Each matched virtual mRNA molecule is repressed by `alpha` (default `80%`, leaving `0.2` residual molecule units; adjustable in the GUI):

```text
baseline_units_gene = T0_tpm_gene / 1e6 * virtual_mrna_total
matched_units_1_gene = baseline_units_gene * (1 - alpha * matched_1_gene / virtual_count_gene)
matched_tpm_1_gene = matched_units_1_gene / sum(matched_units_1_all_genes) * 1e6
```

4. Derive the gene-specific multiplicative correction parameter `R_gene` to establish **Data A** (`1e6` TPM):

```text
R_gene = T0_tpm_gene / matched_tpm_1_gene
DataA_tpm_gene = (matched_tpm_1_gene * R_gene) / sum(matched_tpm_1_all_genes * R_all_genes) * 1e6
```

5. After perturbing the target miRNA and re-matching against the original mRNA background (`matched_tpm_2_gene`), apply the **same** `R_gene` to calculate **Data B** (`1e6` TPM) and extract `≥1.5x` and `≥2.0x` altered gene sets:

```text
DataB_tpm_gene = (matched_tpm_2_gene * R_gene) / sum(matched_tpm_2_all_genes * R_all_genes) * 1e6
```

## Standalone Clean-Environment Reproduction (`v1.17.0`)

To reproduce the complete regression suite (both with and without `numpy`), rebuild the reference SQLite database from official providers, and regenerate the benchmark JSON + Markdown tables in a clean virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run full unit & scientific regression tests (with NumPy and pure-Python fallback)
python3 -m unittest discover -s tests -v
python3 -c "import sys, unittest; sys.modules['numpy'] = None; res = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover('tests')); raise SystemExit(0 if res.wasSuccessful() else 1)"

# 2. Build or upgrade local reference.sqlite (downloads official TargetScan 8.0, MirGeneDB, and HPA tables)
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms

# 3. Reproduce 35-perturbation benchmark JSON and zero-drift Markdown tables
python3 scripts/run_benchmark_evaluation.py \
  --bench-dir /path/to/public_geo_benchmark_inputs \
  --db data/reference.sqlite \
  --out /path/to/output/v1_17_0_benchmark_comparison.json \
  --markdown-out /path/to/output/v1_17_0_benchmark_tables.md
```

When preparing a tagged Git release containing all standalone reproducibility files (while keeping third-party downloads and `data/reference.sqlite` excluded via `.gitignore`):

```bash
git add server/ public/ scripts/ sql/ tests/ README.md METHOD_DESIGN.md CITATION.cff requirements.txt
git commit -m "Release MiRAGE v1.17.0"
git tag -a v1.17.0 -m "MiRAGE v1.17.0"
```
