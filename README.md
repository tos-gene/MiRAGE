# MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator (`v1.24.1`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21832889.svg)](https://doi.org/10.5281/zenodo.21832889)

**MiRAGE (`v1.24.1`, state schema `31`)** is a quantitative intracellular **AGO2–RISC stoichiometry, statistical-mechanical 3'UTR site competition, and causal transcriptome inference platform**. Unlike static sequence-only predictors that assign identical miRNA–target scores in every cell, MiRAGE couples cell-specific small-RNA (NGS, **AQ-seq**, microarray, or empirical **AGO2-IP**) and mRNA abundance with biochemical $K_D$ equilibria, single-Hamiltonian 1D Boltzmann transfer-matrix cooperativity (7-nt steric clash + smooth 8–35 nt TNRC6 avidity), unified non-overlapping sequence-GC-aware CDS + non-conserved 3'UTR sponge buffering, and a wheel-packaged immutable-DB biophysical `.npz` sidecar atlas (`mirage_biophysical_atlas_v1_24_1.npz`: row-stochastic 3'UTR Markov seed sponge `S1`, tissue-resolved cytoplasmic `pM` molarity `S2`, dynamic `.npz` within-site-type $\ln K_D$-residualized post-binding efficacy `S3`, 152-gene deduplicated MRE-free tier-provenanced basal half-lives `S4`, and expanded >250-TF signed CollecTRI/DoRothEA-A human TF regulons `S5`, audited via a **Two-Stage Occupancy vs. FWL Post-Binding Efficacy Biophysical Audit**) to predict both **on-target repression** and **indirect endogenous derepression** (reporting both physical `calibrated_log2_fold_change` and fractional competition derepression $\eta_g^{\text{hijack}}$ / $Z_{\text{hijack}}$) when finite AGO2 is hijacked. Beyond forward simulation, MiRAGE provides a **sub-second zero-copy CSR 4-stage in-memory pipeline (`solve_equilibrium` -> `estimate_effects` -> `classify_candidates` -> `export_files`)**, **zero-tempdir in-memory $2^3=8$ Shapley single-cell state competition rewiring (`compare_cell_states` / `mirage diff-rewire`)**, **pivotal Freedman–Lane WLS full-rank Frisch–Waugh–Lovell multi-family reverse inference with variance-weighted Gauss–Markov contrast disambiguation (`D6`)**, **precursor-mass-conserving 5'-isomiR rewiring**, **emergent CVaR therapeutic specificity sweet-spot curves (`S_lambda(c)`) + Gauss–Hermite NLME donor dosing**, **exact survival-space APA critical $\Delta C_t^*$ witness RT-qPCR primer design**, and **HC2/Bell–McCaffrey/Fieller 4-arm CRISPR mediation, strand-exact `H840A` Prime Editing & zero-collision Arm-4 rescue, & turnkey fail-closed `EXT-03` wet-lab execution kit & preregistration/evaluation (`mirage design-ext03` / `preregister-ext03` / `evaluate-ext03`)** across a strict-CSP Web UI, single-pass sparse-`AnnData` Python SDK (`mirage_core`), and CLI (`mirage`).

### Why MiRAGE? — 7-Axis Capability Matrix vs. Existing Tools

| Capability Axis | Static TargetScan 8.0 | McGeary 2019 Biochemical | Sylamer / `limma::camera` | `miRBooking` | **MiRAGE `v1.24.1`** |
|---|---|---|---|---|---|
| **1. Finite-AGO2 Loading Competition & Indirect Derepression** | No (static score) | No (fixed free guide) | No | Partial (no Stage-1 loading saturation or apo-AGO2 turnover) | **Yes** (Stage-1 $5'$-nt MID bias + $R^{0.72}$ saturation + apo-AGO2 turnover $\tau$) |
| **2. 13-nt Steric Exclusion + 8–35 nt TNRC6 Boltzmann Cooperativity** | Heuristic distance term | Independent site sum | No | Independent site mass action | **Yes** (exact 1D Boltzmann transfer matrix inside $\ln Z$, $\theta_r$, and Newton $\mathrm{Cov}(I_a, I_b)$) |
| **3. Isoform / Tandem APA / ALE Uncertainty Bounds** | Fixed reference AIR | Single UTR | No | Equal/fixed transcript table | **Yes** (certified joint `(UTR, affinity, TF)` outer intervals + unmeasured APA flags) |
| **4. Precursor-Conserving 5'-isomiR Seed Rewiring & ZSWIM8 TDMD** | Canonical families only | Custom 12-mer KD | K-mer words only | Static guide IDs | **Yes** ($\pm 1\text{–}3\text{ nt}$ hairpin mass conservation + $g_2$-mismatch `3prime_comp` + TDMD detection) |
| **5. Multi-Family Collinear Reverse Driver Deconvolution** | N/A | N/A | Marginal per-word / per-set | N/A | **Yes** (`[1, cov_e]` FWL Moore–Penrose + $k \ge 3$ eigen-subspace grouping + BLAS permutations) |
| **6. Multi-Donor NLME Dose Calibration & 4-Arm CRISPR Mediation** | N/A | N/A | N/A | N/A | **Yes** (boundary-exact log-$\text{EC}_{50}$ BLUP, de-deadlocked LODO CV, batch-orthogonal 4-arm rescue) |
| **7. Interactive Web Workbench + Python `AnnData` SDK + CLI** | Web / static TSVs | Code scripts | R / CLI | R package | **Yes** (zero-dependency CSP Web UI + `MirageEngine` Python SDK + `mirage` CLI) |

### 60-Second Quickstart (Web UI, Python SDK, & CLI)

```bash
# 1. Initialize synthetic demo DB and launch Web Workbench (http://127.0.0.1:8080)
python3 scripts/init_db.py --reset --with-demo-data
python3 server/app.py --host 127.0.0.1 --port 8080

# 2. Command-Line Interface (CLI)
python3 -m mirage_core info --db data/reference.sqlite
python3 -m mirage_core benchmark --quick --db data/reference.sqlite
python3 -m mirage_core protocol-card --mirna hsa-miR-155-5p --effect mimic_35pct --out protocol.md
```

```python
# 3. Python SDK (`mirage_core` — works with dicts, TSVs, or scanpy/AnnData objects)
from mirage_core import MirageEngine

engine = MirageEngine("data/reference.sqlite")
base = engine.fit_baseline(
    mirna_counts={"hsa-let-7a-5p": 2400, "hsa-miR-155-5p": 40},
    baseline_tpm={"HMGA2": 180.0, "SOCS1": 220.0, "GAPDH": 999600.0},
    tissue="liver",
    condition="normal",
)
pert = engine.predict_perturbation(base["jobId"], mirna="hsa-miR-155-5p", effect="mimic_35pct")
print(pert["wetlabProtocolCard"]["markdownProtocol"])
```

### Explicit Scope of Validity
- **Primary Validated Regime**: Acute (24–48 h) intracellular miRNA mimic, CRISPR KO, LNA-ASO steric blockade, and 5'-isomiR perturbations where post-transcriptional mRNA destabilization and AGO2 loading competition dominate.
- **Exploratory / Assumption-Gated Regimes**: Chronic steady-state knockouts (`tfCascadeMode="chronic"`) include secondary TF-network remodeling marked exploratory; single-concentration `nM` mimic recommendations require empirical 3-stage calibration passing Leave-One-Donor-Out CV (`canRecommendSingleConcentrationNm = True`); and unmeasured distal APA usage is explicitly flagged via `apa_assumption_dependent_1_5x`.
- **Full Revision History**: See [`CHANGELOG.md`](CHANGELOG.md), [`REVISION_ARCHIVE_v1_16_to_v1_24_0.md`](REVISION_ARCHIVE_v1_16_to_v1_24_0.md), and [`RELEASE_NOTES_v1_16_0_to_v1_24_0.md`](RELEASE_NOTES_v1_16_0_to_v1_24_0.md) for every mathematical, statistical, and systems change from `v1.16.0` through `v1.24.1`.

## v1.24.1 sample-level ablation, two-stage biophysical audit & external replication (`EXT-01` & `EXT-02`)

The Stage 5 report in `data/validation/v1_24_1_library_benchmark.json` and controlled ablation ledger `data/validation/v1_24_1_ablation_table.md` (succeeding archived `v1_24_0_library_benchmark.json`, `v1_23_5_library_benchmark.json`, `v1_23_4_library_benchmark.json`, and `v1_22_6_library_benchmark.json`) cover 28 human miRNA perturbations across 58 individual GEO libraries. The primary contrast gives each treated biological replicate equal weight and uses the other transfections from its own batch as controls. Shared control GSMs are listed for every contrast. HeLa lsy-6 comparisons are reported separately for batches containing that measured exogenous control. Neither series includes a reagent-only mock. The HEK293FT loading background uses the original HEK293T small-RNA proxy. These development-series data support reproducibility within the observed cell lines, with explicit `calibrationCoefficientProvenance` disclosing Leave-One-Perturbation-Out (`LOO`) amplitude calibration on `GSE140217`/`GSE140218` versus strictly out-of-study external evaluation on `GSE52530`/`GSE197483`.

The models (including canonical `continuous_langmuir_v1_24_1` unified on non-overlapping `S1+CDS` buffering with `nonconservedSeedSpongeFraction = 0.25` and `cdsSweepFraction = 0.30`, plus the full `L0`–`L9` sequential progression and `4` Leave-One-Layer-Out `LOLO` drop-one ablations) are scored on the same baseline-expressed genes with a 1.5-fold threshold and tie-aware top-20 scoring. Each experiment contributes one value to the macro average. The direct-target mean shift interval uses residual variance across libraries in an additive batch and condition model after averaging target genes within each library. This interval conditions on the observed design and assumes independent libraries with common residual variance. The deposited data already select expressed transcripts with a dominant UTR isoform.

Obtain the non-batch-normalized logTPM supplement and family SOFT for [GSE140217](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140217/) and [GSE140218](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE140nnn/GSE140218/). In `LIBRARIES`, name the supplements `GSE140217_logtpm.tsv.gz` and `GSE140218_logtpm.tsv.gz`; keep the original `*_family.soft.gz` filenames. Use the existing benchmark inputs in `BENCH` for transcript mapping and the GSE303781 small-RNA profiles. All input hashes are in the report. From the repository root, run the following in two fresh processes using writable output paths:

```sh
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out first.json
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with first.json --out data/validation/v1_24_1_library_benchmark.json --ablation-md-out data/validation/v1_24_1_ablation_table.md
```

Across the 28 contrasts, mean upward Hits@20 was 1.96 with loading competition alone (`ap_up_all = 0.0473`), 1.36 with the canonical `v1.24.1` coupled model (`hits_down_at_20 = 10.01`, `roc_up_all = 0.6418`, `ap_up_all = 0.0450`, `cal_slope_all = 1.0531`), 1.61 with `L7_minus_CDS` (`cal_slope_all = 0.8076`), 1.50 with `L8_Plus_Ribosome_Shielding_Probe` (`hits_down_at_20 = 10.26`), 1.50 with the calibrated linear comparator and 0.41 with TargetScan. In the Two-Stage Orthogonal Biophysical Audit, within-site-type $\ln K_D$-orthogonalized post-binding context efficacy (`S3`) yields a positive Frisch–Waugh–Lovell occupancy-conditioned residual Spearman (`mean = +0.0344`, `95% CI = [+0.0149, +0.0540]`, `19/28` contrasts positive, cluster sign-flip `p = 0.001953`). While upward ranks carry genuine displacement signal (`roc_up_all = 0.6418` vs `0.5088` static TargetScan), physiological AGO2 eviction rarely exceeds `+0.585 log2FC` (`1.5x`) in isolation (`cand_count_up_1_5x = 0.0` on `fractional_derepression_eta`), so upward candidate triage uses top-K ranking, `competition_hijack_z_score`, or physiological `+0.25 log2FC` alongside physical `calibrated_log2_fold_change`.

The library replay scores the same baseline-eligible genes while including every available positive mock-background abundance in the competition simulation. The deposited library matrices cover a restricted transcript set. The output carries the size of each input set, the matched HeLa lsy-6 metrics on the same ranked set, and batch-residual sensitivity of paired model differences. With five HeLa batches and three HEK293FT batches that sensitivity is descriptive.

### External replication

`data/validation/v1_24_1_external_protocol.json` (and backward-compatible `v1_24_0_external_protocol.json` / `v1_23_5_external_protocol.json` / `v1_22_6_external_protocol.json`) fixes both ranking endpoints, the guide perturbations, the model parameters and the biological libraries. The GSE52530 HeLa comparison uses pUC19 controls and a same-cell-line small-RNA proxy from GSE303781. A mock-independent RefSeq exon-length rule selects one representative from the author-deposited transcript RPKMs. The GSE197483 HEK293T comparison uses reagent-only mock libraries and two untreated-by-mimic small-RNA libraries from the same experiment (GSE196460). Each study shares controls across two contrasts. The study scores are retrospective, with two libraries per arm, and condition on the inferred exposure and fixed ranks.

The external protocol pins ten public source files and the prepared gene and small-RNA matrices. Place the GSE197483 and GSE196460 RAW tarballs, GENCODE v29 GTF, miRBase 23.1 human GFF3, and the family SOFT records in `LIBRARIES` alongside the GSE52530 HeLa expData and family SOFT. Use the filenames in the protocol. The hg19 refFlat and GSE303781 miRNA counts go in `BENCH`. `scripts/prepare_geo_hek293t.py` includes a built-in pure-Python BigWig v4 reader (`mirage_core/bigwig_pure.py`), so `pyBigWig` C compilation is optional. From a clean checkout with a locally prepared reference DB, run both independent replays:

```bash
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out external-first.json
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with external-first.json --out data/validation/v1_24_1_external_mock_validation.json --table-out data/validation/v1_24_1_external_study_table.md
python3 scripts/evaluate_goal_criteria.py
```

The release evaluator verifies source digests, sample identities, candidate weights, threshold calls across nine resampling patterns, direct-target effects, derived summaries and independent replay agreement. Save the second Stage 5 library replay above to `data/validation/v1_24_1_library_benchmark.json` to verify the current build's library results.

The [generated external study table](data/validation/v1_24_1_external_study_table.md) reports directional Hits@20 differences versus AGO2-calibrated linear TargetScan under the canonical `Full model (Canonical)` (`v1.24.1`), alongside per-cohort `paperPresetSensitivityV1_24_1` (`nested_cv_calibrated`, `raw_biophysical`, and LOLO drop-one ablations) and `officialRMirbookingExecution` input-alignment digests. Each pair of contrasts within a study shares its control libraries. For each 2+2 sample contrast, the direct-target RNA endpoint reports the observed-library resampling range and explicitly marks the population confidence interval as unavailable. Hits@20 reports descriptive resampling percentiles conditional on the fixed rankings and assumed exposure. Two biological libraries per arm cannot substantiate the nominal coverage of the former 95% intervals.

Ranking and fold-change calibration answer different questions. Inspect the directional candidate counts, precision and recall at the model's own 1.5-fold threshold before using that threshold to select experimental candidates. The study table reports candidate ranking performance. The v1.22.5 JSON remains available as an archived replay. Use the current report for uncertainty and internal-comparator results.

The HEK293T gene values are relative exonic coverage densities. Mature-miRNA background values are total-small-RNA coverage proxies. The analyses do not establish dose-to-AGO2 calibration, target-site mediation, or across-study predictive superiority. The GSE294333 atrial fibroblast arm remains a donor-matched intake audit pending a context-appropriate mature-miRNA profile. Existing generic donor-matched TPM manifests accept donor IDs in `mockUnits` and `treatedUnits`. For the prospective design, see [Methods](METHOD_DESIGN.md#v1224-prospective-validation).

## v1.22.2 inference and validation changes

Resolved-supply attribution checks both guide-level AGO2 reconstruction and the primary RNA effect. The output retains measured endpoint diagnostics and marks unidentifiable attributions. Paired experimental mediation adjusts deletion, rescue and specificity contrasts for donor and batch effects. New-donor dose calibration fits its curve, variation and dose range within each training fold. Reverse MiRAGE reports analytic and empirical permutation results separately for identifiable groups of collinear families.

For a native 3′ compensatory audit, pass `--utr-fasta` and `--native-3p-annotation` (assembly and transcript release) to the benchmark CLI. Use FASTA headers `>GENE|VERSIONED_TRANSCRIPT` and the DB's 1-based inclusive UTR coordinate system. Optional `--native-3p-controls` accepts a TSV with `guide`, `gene`, `transcriptId`, `start`, `end`, `siteType`, `bindingObserved` (0 or 1), and `evidenceId`. Supply a predeclared panel with independent positive and matched negative binding controls. Missing or incompatible transcripts remain in the reported denominator. Historical synthetic motif checks evaluate implementation behavior.

For additional external studies, include `studyAccession` in each manifest cohort and use stable library identifiers as column names. The v1.22.6 readiness gate verifies the entire frozen four-contrast panel and the descriptive resampling ranges for both directions, and the published summary table. The prospective gate uses `prospectiveExperiment` with `preregistrationSha256`, `doseObservations`, `frozenDoseModelCurve`, and `mediationInputs` (keyword arguments to the mediation verifier, including raw biological-unit measurements with batch labels). All three gates require the reproducibility manifest for the matching build and database.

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
- `scripts/generate_counterexample_verification.py`: dual-backend (`NumPy` and `pure_python`) counterexample verification generator producing `data/validation/counterexample_verification_v1_24_1.json`
- `scripts/evaluate_goal_criteria.py`: automated 4-layer scientific, biophysical, statistical, GUI, DB-integrity, and benchmark-evaluator verification runner (`0` source-string checks)
- `pyproject.toml` & `mirage_core/`: installable 30-module Python SDK (`MirageEngine`, single-pass CSR/CSC/COO `AnnData` aggregator, zero-tempdir $2^3$ Shapley `compare_cell_states`, compiler-free CSR `mmap` site store, immutable-DB `.npz` sidecar atlas) and `mirage` CLI (`info`, `analyze`, `perturb`, `reverse`, `isomir`, `dose-response`, `mediation`, `stoichiometry`, `protocol-card`, `design-ext03`, `preregister-ext03`, `evaluate-ext03`, `diff-rewire`, `benchmark --quick`, `serve`)
- `requirements.txt`: Python >= 3.10 dependency specification for clean-venv benchmark reproduction
- `CITATION.cff`: machine-readable citation metadata (`v1.24.1`)
- `CHANGELOG.md`, `REVISION_ARCHIVE_v1_16_to_v1_24_0.md`, & `RELEASE_NOTES_v1_16_0_to_v1_24_0.md`: complete scientific and technical changelog, item-by-item revision archive, and bilingual GitHub release notes (`v1.16.0` through `v1.24.1`)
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

For analyses performed with version 1.24.1, cite: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.24.1) [Computer software]. Cite the exact source snapshot used for the analysis. (or the release-specific Zenodo version DOI listed on the Zenodo record page; for legacy Version 0.1.0, see https://doi.org/10.5281/zenodo.21832890).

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

## Matching System (Task-Specific Continuous Presets & Discrete `stable_da`)

In the Web Workbench, default task-oriented presets use continuous mass-action equilibrium (`loading_competition_only`, `target_depletion_only`, or `continuous_langmuir` under `paper_benchmark_v1_24_1` / `paper_benchmark_v1_24_1_lineage_stoich` / `paper_benchmark_v1_24_0` / `paper_benchmark_v1_23_5` / `paper_benchmark_v1_23_4` / `paper_benchmark_v1_23`), while the direct low-level API fallback (`matchingMode = "stable_da"`) provides an exact 1-to-1 molecule-level Gale-Shapley Deferred Acceptance system:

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

## Standalone Clean-Environment Reproduction (`v1.24.1`)

To reproduce the complete regression suite (both with and without `numpy`), clean-room PEP 517 wheel verification, dual-backend counterexample verification (`v1.24.1`), reference SQLite database build, and benchmark JSON + Markdown tables in a clean virtual environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run full unit & scientific regression tests (with NumPy and pure-Python fallback)
python3 -m unittest discover -s tests -v
python3 -c "import sys, unittest; sys.modules['numpy'] = None; res = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover('tests')); raise SystemExit(0 if res.wasSuccessful() else 1)"

# 2. Build offline PEP 517 wheel (bundles sidecar .npz, SQL schema, tissues.tsv, Web UI, & server compatibility shim)
python3 -m pip wheel --no-deps --no-build-isolation -w dist .

# 3. Regenerate machine-readable dual-backend counterexample verification manifest
python3 scripts/generate_counterexample_verification.py

# 4. Build or upgrade local reference.sqlite (downloads official TargetScan 8.0, MirGeneDB, and HPA tables)
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms

# 5. Run 4-layer scientific & software verification gate
python3 scripts/evaluate_goal_criteria.py

# 6. Reproduce 35-perturbation benchmark JSON and zero-drift Markdown tables
python3 scripts/run_benchmark_evaluation.py \
  --bench-dir /path/to/public_geo_benchmark_inputs \
  --db data/reference.sqlite \
  --out /path/to/output/v1_24_1_benchmark_comparison.json \
  --markdown-out /path/to/output/v1_24_1_benchmark_tables.md
```

When preparing a tagged Git release containing all standalone reproducibility files (while keeping third-party downloads and `data/reference.sqlite` excluded via `.gitignore`):

```bash
git add pyproject.toml _mirage_build_backend.py MANIFEST.in mirage_core/ server/ public/ scripts/ sql/ tests/ \
  data/tissues.tsv data/demo_mirna_input.csv data/README.md data/sidecars/ data/validation/ \
  README.md METHOD_DESIGN.md CHANGELOG.md REVISION_ARCHIVE_v1_16_to_v1_24_0.md RELEASE_NOTES_v1_16_0_to_v1_24_0.md \
  CITATION.cff PUBLICATION_GUIDE_JA.md THIRD_PARTY_DATA.md DEPLOYMENT_LEGAL_CHECKLIST.md SERVER_CONFIG.md \
  LICENSE requirements.txt .gitignore .gitattributes
git commit -m "Release MiRAGE v1.24.1"
git tag -a v1.24.1 -m "MiRAGE v1.24.1"
```
