# MiRAGE:MicroRNA and RNA matching Algorithm for Global transcriptome evaluator (v1.22.5)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21832889.svg)](https://doi.org/10.5281/zenodo.21832889)

**MiRAGE v1.22.5** (`ANALYSIS_STATE_SCHEMA_VERSION = 24`) is an intracellular AGO2-RISC stoichiometry, isoform-resolved 3'UTR steric competition (tandem APA, owner-keyed sequence-verified alternative last exon with canonical site-type reclassification, dedicated `3prime_comp_2`/`3prime_comp_3` 3'-compensatory FASTA verification preventing cross-mode affinity transfer onto canonical seed sites, unified post-consolidation DB+FASTA site masking and affinity overrides across candidate scoring and discrete/continuous solvers, McGeary-2019 site-type + context-score fallback $\ln K_D$ prior, auto-scanned custom 3'UTR FASTA profiles across all forward and reverse endpoints with separated `db_target_coverage_status` vs `target_coverage_status`, physiological unindexed-guide MRE sponge buffering, smooth $C^\infty$ apo-AGO2 turnover across all baseline active fractions $(0, 1]$ with `unmeasuredTotalAgo2SensitivityRange`, continuous gate-free TF-cascade drive over curated DNA-binding TFs with selective `maskedTfDrivers` / `zero_tf` counterfactuals and Stage-1/2 `[0, 1]` `direct_share` outer box enclosures, fixed-free-concentration Charnes–Cooper linear-fractional bounds, exact calibrated kinetic survival-ratio linear programming, and coupled target-depletion 1D Moore/Krawczyk interval branch-and-bound bounds + differential saddle search under baseline-calibrated isoform-resolved transcript-subpopulation survival summation $M_g^{(B)} = \sum_c M_{g,c}^{(A)} S_{g,c}^{(B)}/S_{g,c}^{(A)}$), guide-resolved biochemical $K_D$ competitive equilibrium, 5-channel capacity-feasible counterfactual attribution with 4-axis intracellular mediation verification (`baselineBindingVerified`, `deletionDependencySupported`, `loadingAndOccupancyShiftConcordant`, `restorationRescueSupported`, plus additive arm+batch contrast estimability gating; `POST /api/options/mediation-verification`), 3-target dose calibration (`knownCalibratedDonor`, `observedCohortMean`, `newUnseenDonor` gated by leave-one-donor-all-doses-out CV), virtual 5'-shifted `5nt_linear` & hairpin-mass-conserving `5' isomiR` analysis, and Frisch–Waugh–Lovell `[1, cov_e]`-projected pre-regularization rank-audited Moore–Penrose multi-family conditional seed-family inference transcriptome simulator.

The **v1.22.5 Research Interface** provides a clean, zero-dependency, CSP-hardened interface featuring:
- **Unified Post-Consolidation DB + FASTA Physical Site Masking, Dedicated `3prime_comp` Verifier, & Custom FASTA Coverage Parity**: Annotates custom 3'UTR FASTA sequences once before candidate ranking and solver dispatch so partial site masking (`maskedSiteKeys`) and sequence motif deletion produce identical retained site counts, occupancies, $\log_2\text{FC}$, and `1.5x` candidate selection across `stable_da`, `greedy`, and `continuous_langmuir`; verifies `3prime_comp_2/3` sites via imperfect seed + contiguous `g13..g16` 3'-pairing without leaking affinity onto canonical `8mer`s; and separates `db_target_coverage_status` from `target_coverage_status`
- **Pre-Regularization Rank & Equivalence-Group Audit + Unregularized Moore–Penrose Conditional Inference in Reverse MiRAGE**: Groups collinear family columns ($\cos\theta_{ij} \ge 1 - 10^{-6}$ in covariate-projected WLS space) into order-invariant equivalence groups (`is_equivalence_group_significant = True`, individual `conditional_q_value = None`, `is_significant = False`) and evaluates individually identifiable families via the exact truncated Moore–Penrose pseudoinverse $\tilde{G}_0^+$ (`unique_observed_target_count`, `residual_information_fraction`)
- **3-Target Dose Calibration (`knownCalibratedDonor` / `observedCohortMean` / `newUnseenDonor`) & Smooth $C^\infty$ Apo-AGO2 Turnover**: Separates cohort-mean concentration fitting (e.g. `5.0 nM`) from new-donor single-concentration recommendation via leave-one-donor-all-doses-out CV (reporting `perDonorDoseSummary`, e.g. `2.5–10.0 nM`), and replaces the `92%` active-fraction switch with a smooth steady-state apo-AGO2 turnover law (`apo_ago2_turnover_ratio`, default `1.0`) plus `[1.0, 2.0, 4.0]` sensitivity bounds
- **4-Axis Intracellular Mediation Audit with Partial-Observation Preservation & Batch-Confounding Gate**: Reports `baselineBindingVerified`, `deletionDependencySupported`, `loadingAndOccupancyShiftConcordant`, and `restorationRescueSupported` separately, preserves even single-clone opposite-direction occupancy/loading shifts without substituting baseline `siteOccupancy`, withholds mediation calls when treatment arms and batches are confounded (`indeterminate_batch_confounded`), and requires a measured `restored` rescue arm for `completeIntracellularMediationProven = True`

## v1.22.5 sample-level replication

The Stage 5 report in `data/validation/v1_22_5_library_benchmark.json` covers 28 human miRNA perturbations. The primary contrast gives each treated biological replicate equal weight and uses the other transfections from its own batch as controls. Shared control GSMs are listed for every contrast. HeLa lsy-6 comparisons are reported separately for batches containing that measured exogenous control. Neither series includes a reagent-only mock. The HEK293FT loading background uses the original HEK293T small-RNA proxy. These development-series data support reproducibility within the observed cell lines.

The four models are scored on the same baseline-expressed genes with a 1.5-fold threshold and tie-aware top-20 scoring. Each experiment contributes one value to the macro average. The direct-target mean shift interval uses residual variance across libraries in an additive batch and condition model after averaging target genes within each library. This interval conditions on the observed design and assumes independent libraries with common residual variance. The deposited data already select expressed transcripts with a dominant UTR isoform.

Obtain the non-batch-normalized logTPM supplement and family SOFT for [GSE140217](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140217/) and [GSE140218](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140218/). In `LIBRARIES`, name the supplements `GSE140217_logtpm.tsv.gz` and `GSE140218_logtpm.tsv.gz`; keep the original `*_family.soft.gz` filenames. Use the existing benchmark inputs in `BENCH` for transcript mapping and the GSE303781 small-RNA profiles. All input hashes are in the report. From the repository root, run the following in two fresh processes using writable output paths:

```sh
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out first.json
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with first.json --out replay_library_benchmark.json
```

Across the 28 contrasts, mean upward Hits@20 was 2.00 with loading competition alone, 1.43 with the coupled model, 1.46 with the calibrated linear comparator and 0.41 with TargetScan. These are point estimates under the individual-library contrast definition. The archived condition-level estimates below use a different control definition.

The v1.22.5 library replay scores the same baseline-eligible genes while including every available positive mock-background abundance in the competition simulation. The deposited library matrices cover a restricted transcript set. The output carries the size of each input set, the matched HeLa lsy-6 metrics on the same ranked set, and batch-residual sensitivity of paired model differences. With five HeLa batches and three HEK293FT batches that sensitivity is descriptive.

### External replication

`data/validation/v1_22_5_external_protocol.json` fixes both ranking endpoints, the guide perturbations, the model parameters and the biological libraries. The GSE52530 HeLa comparison uses pUC19 controls and a same-cell-line small-RNA proxy from GSE303781. A mock-independent RefSeq exon-length rule selects one representative from the author-deposited transcript RPKMs. The GSE197483 HEK293T comparison uses reagent-only mock libraries and two untreated-by-mimic small-RNA libraries from the same experiment (GSE196460). Each study shares controls across two contrasts. The study scores are retrospective, with two libraries per arm, and condition on the inferred exposure and fixed ranks.

The external protocol pins ten public source files and the prepared gene and small-RNA matrices. Place the GSE197483 and GSE196460 RAW tarballs, GENCODE v29 GTF, miRBase 23.1 human GFF3, and the family SOFT records in `LIBRARIES` alongside the GSE52530 HeLa expData and family SOFT. Use the filenames in the protocol. The hg19 refFlat and GSE303781 miRNA counts go in `BENCH`. From a clean checkout with a locally prepared reference DB, run both independent replays. Each invocation quantifies the HEK293T matrices again from the deposited strand tracks.

```bash
python3 -m pip install pyBigWig==0.3.30
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out external-first.json
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with external-first.json --out data/validation/v1_22_5_external_mock_validation.json
python3 scripts/evaluate_goal_criteria.py
```

The release evaluator verifies source digests, sample identities, candidate weights, threshold calls across nine resampling patterns, direct-target effects and independent replay agreement. Save the second Stage 5 library replay above to `data/validation/v1_22_5_library_benchmark.json` to verify the new library results.

The two external studies give the following mean differences versus AGO2-calibrated linear TargetScan, in extra observed 1.5-fold hits per 20 candidates. Each cell averages its two guide contrasts.

| Study | Loading only, up | Full model, up | Loading only, down | Full model, down |
|---|---:|---:|---:|---:|
| [GSE52530](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52530) | +1.50 | −1.00 | +0.50 | +0.50 |
| [GSE197483](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197483) | +1.00 | +0.50 | −1.00 | −2.50 |

The HEK293T gene values are relative exonic coverage densities. Mature-miRNA background values are total-small-RNA coverage proxies. The analyses do not establish dose-to-AGO2 calibration, target-site mediation, or across-study predictive superiority. The GSE294333 atrial fibroblast arm remains a donor-matched intake audit pending a context-appropriate mature-miRNA profile. Existing generic donor-matched TPM manifests accept donor IDs in `mockUnits` and `treatedUnits`. For the prospective design, see [Methods](METHOD_DESIGN.md#v1224-prospective-validation).

## v1.22.2 inference and validation changes

Resolved-supply attribution checks both guide-level AGO2 reconstruction and the primary RNA effect. The output retains measured endpoint diagnostics and marks unidentifiable attributions. Paired experimental mediation adjusts deletion, rescue and specificity contrasts for donor and batch effects. New-donor dose calibration fits its curve, variation and dose range within each training fold. Reverse MiRAGE reports analytic and empirical permutation results separately for identifiable groups of collinear families.

For a native 3′ compensatory audit, pass `--utr-fasta` and `--native-3p-annotation` (assembly and transcript release) to the benchmark CLI. Use FASTA headers `>GENE|VERSIONED_TRANSCRIPT` and the DB's 1-based inclusive UTR coordinate system. Optional `--native-3p-controls` accepts a TSV with `guide`, `gene`, `transcriptId`, `start`, `end`, `siteType`, `bindingObserved` (0 or 1), and `evidenceId`. Supply a predeclared panel with independent positive and matched negative binding controls. Missing or incompatible transcripts remain in the reported denominator. Historical synthetic motif checks evaluate implementation behavior.

For additional external studies, include `studyAccession` in each manifest cohort and use stable library identifiers as column names. The v1.22.5 readiness gate verifies the entire frozen four-contrast panel and the paired comparison intervals for both directions. The prospective gate uses `prospectiveExperiment` with `preregistrationSha256`, `doseObservations`, `frozenDoseModelCurve`, and `mediationInputs` (keyword arguments to the mediation verifier, including raw biological-unit measurements with batch labels). All three gates require the reproducibility manifest for the matching build and database.

## Task-Specific Model Roles & Empirical Validation Scope

MiRAGE is designed as a **mechanism-switching hypothesis workbench** rather than a single monolithic black box claimed to dominate every ranking metric simultaneously. In the archived v1.22.1 documentation benchmark on 28 strict-LOO acute transfections (16 HeLa GSE140217 + 12 HEK293FT GSE140218 condition matrices scored under the unified public reference DB and equal per-perturbation weighting):

| Model | Up ROC-AUC | Up AP | Up Hits@20 | Down ROC-AUC | Down Hits@20 |
|---|---:|---:|---:|---:|---:|
| Static TargetScan | 0.5100 | 0.0154 | 0.31 | **0.6111** | 9.91 |
| Endogenous Calibrated Linear TS | 0.6162 | 0.0317 | 1.07 | 0.5442 | 9.91 |
| MiRAGE `loading_competition_only` | **0.6202** | **0.0366** | **1.68** | 0.5449 | **10.23** |
| MiRAGE `continuous_langmuir` (Full Coupled) | 0.6189 | 0.0332 | 1.14 | 0.5478 | 10.19 |

- **Acute Upregulated Candidate Discovery (`loading_competition_only`, GUI preset `upregulation_top20_loading_only`)**: Recommended primary hypothesis generator when selecting Top-20 genes derepressed via finite-AGO2 loading competition (`Up Hits@20 = 1.68` [47 total true `>=1.5x` hits across 28 perturbations vs 30 for `Endogenous_Calibrated_Linear_TS`; 16 wins, 11 ties, 1 loss], `Up AP = 0.0366`, `Up ROC-AUC = 0.6202`).
- **Direct On-Target Repression Ranking (`target_depletion_only`, GUI preset `direct_repression_depletion_only`, & TargetScan baselines)**: Recommended when ranking direct repression targets of the perturbed guide without loading-redistribution counter-shifts.
- **Full Coupled Mechanism Reference & Sensitivity Analysis (`continuous_langmuir`, GUI preset `paper_benchmark_v1_22_2`)**: Integrates loading competition and target-depletion sequestration simultaneously for 5-channel counterfactual attribution, discordant-arm prospective experimental design, and joint `(3'UTR isoform, site affinity, TF cascade)` sign/threshold sensitivity auditing (`Up Hits@20 = 1.14` [32 vs 30 hits], with opposite cohort ordering: HeLa `0.81 vs 1.19` and HEK293FT `1.58 vs 0.92`; uniform predictive superiority of the full coupled model is intentionally **not** claimed).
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
- `scripts/generate_counterexample_verification.py`: dual-backend (`NumPy` and `pure_python`) counterexample verification generator producing `data/validation/counterexample_verification_v1_22_1.json`
- `scripts/evaluate_goal_criteria.py`: automated 4-layer scientific, biophysical, statistical, GUI, DB-integrity, and benchmark-evaluator verification runner
- `requirements.txt`: Python >= 3.10 dependency specification for clean-venv benchmark reproduction
- `CITATION.cff`: machine-readable citation metadata (`v1.22.5`)
- `CHANGELOG.md`: complete scientific and technical changelog (`v1.16.0` through `v1.22.5`)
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
- `POST /api/options/stoichiometry-sensitivity`: fixed-ratio discretization convergence & stoichiometry ratio sweep
- `POST /api/options/mediation-verification`: pathway-specific intracellular mediation verification (paired donor or unpaired Welch CRISPR clone rescue + partial mediation)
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

For general references to the MiRAGE project, cite: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator*. Zenodo. https://doi.org/10.5281/zenodo.21832889

For analyses performed with version 1.22.5, cite: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.22.5) [Computer software]. Cite the exact source snapshot used for the analysis. (or the release-specific Zenodo version DOI listed on the Zenodo record page; for legacy Version 0.1.0, see https://doi.org/10.5281/zenodo.21832890).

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

## Standalone Clean-Environment Reproduction (`v1.22.5`)

To reproduce the complete regression suite (both with and without `numpy`), dual-backend counterexample verification (`v1.22.5`), reference SQLite database build, and benchmark JSON + Markdown tables in a clean virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run full unit & scientific regression tests (with NumPy and pure-Python fallback)
python3 -m unittest discover -s tests -v
python3 -c "import sys, unittest; sys.modules['numpy'] = None; res = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover('tests')); raise SystemExit(0 if res.wasSuccessful() else 1)"

# 2. Regenerate machine-readable dual-backend counterexample verification manifest
python3 scripts/generate_counterexample_verification.py

# 3. Build or upgrade local reference.sqlite (downloads official TargetScan 8.0, MirGeneDB, and HPA tables)
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms

# 4. Run 4-layer scientific & software verification gate
python3 scripts/evaluate_goal_criteria.py

# 5. Reproduce 35-perturbation benchmark JSON and zero-drift Markdown tables
python3 scripts/run_benchmark_evaluation.py \
  --bench-dir /path/to/public_geo_benchmark_inputs \
  --db data/reference.sqlite \
  --out /path/to/output/v1_22_5_benchmark_comparison.json \
  --markdown-out /path/to/output/v1_22_5_benchmark_tables.md
```

When preparing a tagged Git release containing all standalone reproducibility files (while keeping third-party downloads and `data/reference.sqlite` excluded via `.gitignore`):

```bash
git add server/ public/ scripts/ sql/ tests/ data/tissues.tsv data/demo_mirna_input.csv data/README.md data/validation/ \
  README.md METHOD_DESIGN.md CHANGELOG.md CITATION.cff PUBLICATION_GUIDE_JA.md \
  THIRD_PARTY_DATA.md DEPLOYMENT_LEGAL_CHECKLIST.md SERVER_CONFIG.md LICENSE requirements.txt .gitignore .gitattributes
git commit -m "Release MiRAGE v1.22.5"
git tag -a v1.22.5 -m "MiRAGE v1.22.5"
```
