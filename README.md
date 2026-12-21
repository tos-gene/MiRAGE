# MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator (`v1.25.6`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21832889.svg)](https://doi.org/10.5281/zenodo.21832889)
[![DOI v1.25.6](https://zenodo.org/badge/DOI/10.5281/zenodo.25490597.svg)](https://doi.org/10.5281/zenodo.25490597)
![Version](https://img.shields.io/badge/release-v1.25.6%20%28schema%2031%29-0b6bcb)
![License](https://img.shields.io/badge/license-MIT-115e59)
![Python](https://img.shields.io/badge/python-%3E%3D3.10%20%7C%20zero--C--compile-1f7a4c)
![Backend](https://img.shields.io/badge/solver-NumPy%20%2B%20pure--Python-5a4fcf)
![Security](https://img.shields.io/badge/security-zero--pickle%20.npz%20%7C%20strict--CSP%20%7C%20RO%20wheel-8a4b08)

**MiRAGE** models competition for a finite pool of guide-loaded AGO2. Use it to compare direct repression, displacement of endogenous guides and the predicted net mRNA change under explicit assumptions. It cannot establish a causal mechanism from expression data alone.

The current release is `v1.25.6`, state schema `31`, preset `paper_benchmark_v1_25_6`. The reference database and v1.25.4 atlas are unchanged. Recompute the baseline after upgrading. Older preset IDs select historical options on the current solver. Use an archived executable to reproduce a prior release exactly.

---

## Figure 1 — Closed-System Biophysical Architecture & Wet-Lab Loop

```mermaid
flowchart LR
  subgraph P1["A. Stage-1 Finite-AGO2 Loading"]
    S1A["Small-RNA Supply (TruSeq R^0.72 / 4N-UMI AQ-seq R^1.0 / Empirical AGO2-IP)"]
    S1B["5'-nt MID Bias + Apo-AGO2 Turnover (tau = 2.5)"]
    S1A --> S1B
  end

  subgraph P2["B. 1D Boltzmann Transfer-Matrix & Coupled Steady-State"]
    S2A["7-nt Steric Clash + 8-35 nt TNRC6 Cooperativity (ln Z, theta_r, Cov, P_adj)"]
    S2B["Unified S1+CDS Decoy Sink + KD-Orthogonal Physical-Decay S3 Efficacy"]
    S2C["Coupled Guide-mRNA Steady-State (M_B = M_A * S_B / S_A)"]
    S2A --> S2C
    S2B --> S2C
  end

  subgraph P3["C. 3-Quantity Derepression & Causal Deconvolution"]
    S3A["Net Effect (calibrated_log2_fold_change)"]
    S3B["Physical Eviction (calibrated_ago2_eviction_log2fc) + Headroom-Gated eta"]
    S3C["5 Counterfactual Channels + Exact 2^3=8 Shapley Cell-State Rewiring"]
    S3D["Pivotal Freedman-Lane WLS Reverse MiRAGE + D6 Contrast Disambiguation"]
  end

  subgraph P4["D. 10-Minute Wet-Lab Closed Loop (EXT-03)"]
    S4A["Survival-Space APA Critical DeltaCt* Witness RT-qPCR"]
    S4B["Strand-Exact H840A Prime Editing epegRNA + psiCHECK-2 4-Arm Rescue"]
    S4C["IDT Bulk Order TSVs + Multi-Donor NLME LODO Calibration & Preregistration"]
  end

  S1B --> S2A
  S1B --> S2B
  S2C --> S3A
  S2C --> S3B
  S2C --> S3C
  S2C --> S3D
  S3A --> S4B
  S3B --> S4A
  S3D --> S4C
```

---

## Reading model outputs

- `calibrated_log2_fold_change` ranks the net predicted effect. A direct site can coexist with an opposing shift from endogenous guide redistribution.
- `calibrated_ago2_eviction_log2fc` isolates a modeled component. Its sign alone cannot predict the net response. A zero-site result means the reference annotation lacks a recognized site.
- `fractional_derepression_eta` is a regularized fraction, and `competition_hijack_z_score` describes relative rank within the modeled background. Neither is a probability of an experimental response.
- Use the matched loading-only, calibrated linear and full models for different hypotheses. Compare results on identical genes, cohorts and endpoints. The current public benchmarks do not establish universal superiority over these alternatives or official miRBooking.

## 60-Second Quickstart (Doctor, Demo, Web UI, Python SDK, & CLI)

```bash
# 1. Verify environment, initialize synthetic demo DB, and run 10-second closed-loop showcase
python3 -m mirage_core doctor
python3 -m mirage_core init-db --db data/demo_reference.sqlite --reset --with-demo-data
python3 -m mirage_core closed-loop-demo --out-dir /tmp/mirage_demo_kit

# 2. Launch strict-CSP Web Workbench (http://127.0.0.1:8080)
python3 -m mirage_core serve --db data/demo_reference.sqlite --host 127.0.0.1 --port 8080

# 3. Quick 6-pillar verification benchmark & protocol card
python3 -m mirage_core info --db data/reference.sqlite
python3 -m mirage_core benchmark --quick --db data/reference.sqlite
python3 -m mirage_core protocol-card --db data/reference.sqlite --mirna hsa-miR-155-5p --effect mimic_35pct --out protocol.md
```

```python
# 4. Python SDK (`mirage_core` — dicts, TSVs, or single-pass CSR/CSC/COO scanpy/AnnData)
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

---

## Empirical evaluation and reproducibility

The [assessment ledger](data/validation/goal_evaluation_summary.json) separates software and public-data checks from the prospective evidence required for full scientific readiness. A passing computational suite does not measure the proportion of correct biological predictions.

In v1.25.6 the finite-time prediction, uncertainty summaries and dose checks use the same assay duration. A `transient_envelope_evaluated_scenarios_only` interval can contain unattained values. Treat an unresolved threshold or sign change as unknown. Zero hours gives the baseline. Omit the duration to compute steady state.

The [version comparison](data/validation/v1_25_6_release_accuracy.json) records per-contrast scores and prediction digests. The v1.25.3 row uses its settings on the v1.25.4 solver. The other historical rows use tagged code. See [release notes](RELEASE_NOTES.md) for interpretation.

### EXT-01 · Acute development series

The [ablation table](data/validation/v1_25_6_ablation_table.md) and [primary scores](data/validation/v1_25_6_library_benchmark.json) cover 58 GEO libraries and 28 contrasts. Two libraries for each of 28 perturbations contribute 56 treated observations. The other libraries can contribute controls. These are comparisons with other transfections in the same batch. They share controls. The data have been used during development, including gain calibration.

For each held-out contrast, exclude training contrasts sharing any treated or control GSM. The residual analysis weights within-batch replicate correlations by replicate count. Its eight-batch inference conditions on model predictions and is exploratory. Historical presets in the ablation table use the current code.

```bash
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out first.json
python3 scripts/replay_geo_libraries.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with first.json \
  --out data/validation/v1_25_6_library_benchmark.json --ablation-md-out data/validation/v1_25_6_ablation_table.md
```

### EXT-02 · External comparisons with mock controls

The [locked protocol](data/validation/v1_25_6_external_protocol.json), [study table](data/validation/v1_25_6_external_study_table.md) and [primary results](data/validation/v1_25_6_external_mock_validation.json) cover two retrospective studies. The two contrasts in each study share controls. Prior access to published outcomes limits claims of prospective generalization.

The external [miRBooking CLI](https://github.com/major-lab/mirbooking) requires FASTA accessions matching the transcript and guide tables. The wrapper combines one pM quantity per accession and accepts a seed score table via `MIRBOOKING_SEED_SCORES` where required. Report official results only when `officialExecuted` is true and both conditions cover the evaluation set. An internal mass-action reference is listed separately.

```bash
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --out external-first.json
python3 scripts/replay_external_hela.py --db "$DB" --bench-dir "$BENCH" --library-dir "$LIBRARIES" --compare-with external-first.json \
  --out data/validation/v1_25_6_external_mock_validation.json --table-out data/validation/v1_25_6_external_study_table.md
```

### EXT-04 · Exposure, cross-platform and chronic comparisons

See the [table](data/validation/v1_25_6_modality_table.md) and [underlying results](data/validation/v1_25_6_modality_and_chronic_benchmark.json). Total small-RNA shares and purified AGO2 preparations measure different quantities from cellular AGO2 loading. The 346 balanced label allocations reuse 24 libraries. Each allocation is flagged when any tested direction has an unrounded BH q value below 0.05. The observed fraction describes these allocations only. A four-clone comparison has just six labeled allocations.

```bash
python3 scripts/replay_modality_and_chronic.py --db "$DB" --bench-dir "$BENCH" --ext-dir "$LIBRARIES" --out ext04-first.json
python3 scripts/replay_modality_and_chronic.py --db "$DB" --bench-dir "$BENCH" --ext-dir "$LIBRARIES" --compare-with ext04-first.json \
  --out data/validation/v1_25_6_modality_and_chronic_benchmark.json --md-out data/validation/v1_25_6_modality_table.md
```

For the history of these analyses see the [changelog](CHANGELOG.md) and [release notes](RELEASE_NOTES.md).

## Repository Layout

- `pyproject.toml`, `_mirage_build_backend.py`, & `mirage_core/`: installable 39-module acyclic Python SDK (`MirageEngine`, single-pass CSR/CSC/COO `AnnData` aggregator, $2^3 = 8$ Shapley `compare_cell_states`, compiler-free CSR `mmap` site store, zero-pickle `.npz` sidecar atlas, tail-`sys.meta_path` `.pth` legacy `server` compatibility shim with `SOURCE_DATE_EPOCH` deterministic wheel builds) and `mirage` CLI (`doctor`, `init-db`, `closed-loop-demo`, `audit-geo-intake`, `info`, `analyze`, `perturb`, `reverse`, `isomir`, `dose-response`, `mediation`, `stoichiometry`, `protocol-card`, `design-ext03`, `preregister-ext03`, `evaluate-ext03`, `diff-rewire`, `benchmark --quick`, `serve`)
- `public/`: strict-CSP Web Workbench (`index.html`, `styles.css`, `app.js`) with 4-quadrant Tug-of-War phase portrait, 3-tab candidate triage, 5 counterfactual channels, `D6` qPCR disambiguation card, and 1-click Shapley cell-context rewiring
- `server/app.py` & `server/analysis.py`: read-only `site-packages`-safe bounded HTTP server (`Host`/`Origin`/`Sec-Fetch-Site`/`Content-Type` DNS-rebinding & CSRF guards) and legacy compatibility entrypoints
- `sql/schema.sql`, `scripts/init_db.py`, `scripts/fetch_reference_data.py`, `scripts/import_hpa_expression.py`, `scripts/build_reference_db.py`, `scripts/build_biophysical_sidecar.py`: reference SQLite schema/builders and unsupervised static `.npz` sidecar builder
- `scripts/replay_geo_libraries.py`, `scripts/replay_external_hela.py`, `scripts/replay_modality_and_chronic.py`, `scripts/run_official_mirbooking_cli.py`, `scripts/run_benchmark_evaluation.py`, `scripts/generate_counterexample_verification.py`, `scripts/evaluate_goal_criteria.py`: deterministic dual-process public-GEO replay runners, upstream C `mirbooking` CLI runner, dual-backend counterexample generator (`data/validation/counterexample_verification_v1_25_4.json`), and universal-provenance-verified Dual-Denominator Readiness evaluator
- `METHOD_DESIGN.md`, `DESIGN_DECISIONS_v1_25_4.md`, `THIRD_PARTY_DATA.md`, `DEPLOYMENT_LEGAL_CHECKLIST.md`, `PUBLICATION_GUIDE_JA.md`, `SERVER_CONFIG.md`, `CITATION.cff`: mathematical methods, 4-researcher trade-off consensus specification, third-party data governance, public service legal checklist, Japanese publication checklist, and citation metadata (`v1.25.6`)

---

## Production Reference DB & Local Web Server

```bash
# Build local data/reference.sqlite from official TargetScanHuman 8.0, MirGeneDB, and Human Protein Atlas URLs
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms

# Verify an existing reference DB without rebuilding
python3 scripts/fetch_reference_data.py --db data/reference.sqlite --verify-only

# Launch local Web Workbench behind localhost (or behind Nginx for protected deployments)
MIRAGE_DB=/path/to/reference.sqlite \
MIRAGE_RESULTS=/path/to/results \
python3 server/app.py --host 127.0.0.1 --port 8080
```

### HTTP Endpoints Exposed by `server/app.py`
- `GET /`: strict-CSP Web Workbench UI
- `GET /api/config`: tissue list, seed-family metadata, canonical presets (`paper_benchmark_v1_25_6`), and DB status
- `POST /api/stage-baseline-rna`: streaming upload for custom Control RNA-seq (`Gene Symbol, TPM` CSV/TSV/gz)
- `POST /api/analyze` & `POST /api/analyze-upload`: miRNA table (`ngs`, `aqseq`, `microarray`) or streaming FASTA/FASTQ/gzip/ZIP submission
- `POST /api/options/mirna-perturbation` (alias `/api/options/mirna-amplification`): fold, exogenous mimic pool share (`5%`–`50%`), downregulation, or 3-stage experimental modality (`crispr_ko`, `crispr_all_loci_ko`, `cluster_ko`/`cluster_oe`, `antagomir_degradation`, `lentiviral_oe`, `lna_antagomir`, `tough_decoy`, or empirical `postPerturbationAgo2Ip`)
- `POST /api/options/diff-rewire`: zero-tempdir $2^3 = 8$ Shapley single-cell / cross-context competition rewiring with inline `shapleySvg`
- `POST /api/options/dose-response`: 5-point exogenous mimic sweep (`5%`–`50%`), emergent CVaR specificity sweet-spot $S_\lambda(c)$, and multi-donor Gauss–Hermite NLME LODO calibration
- `POST /api/options/reverse-mirage`: pivotal Freedman–Lane WLS full-rank Frisch–Waugh–Lovell multi-family driver inference with `D6` contrast disambiguation
- `POST /api/options/isomir`: precursor-mass-conserving $\pm 1\text{–}3\text{ nt}$ 5' cleavage isomiR seed-rewiring analysis
- `POST /api/options/stoichiometry-sensitivity`: fixed-ratio discretization convergence & stoichiometry ratio $\rho$ sweep
- `POST /api/options/mediation-verification`: HC2/Bell–McCaffrey/Fieller 4-arm CRISPR/reporter mediation verification
- `GET /api/results/{job_id}/{file}.csv`: result CSV downloads (`data_a.csv`, `match_pairs.csv`, `normalized_mirna.csv`, `matching_diagnostics.csv`, `data_attribution.csv`, and per-`optionRunId` perturbation `changed_1_5x.csv`, `changed_2_0x.csv`, `data_b.csv`)

### Input Formats, Privacy Boundary, & Matching Modes
- **Accepted small-RNA inputs**: two-column CSV/TSV (`expression`, `count`, `counts`, `reads`, `rpm`, `tpm`, `signal`, `intensity`, or `AQ-seq` UMI counts) and read-sequence `.fa`/`.fasta`/`.fastq`/`.gz`/`.zip` files (mapped deterministically to human miRBase IDs in TargetScanHuman 8.0, with MirGeneDB alias/sequence compatibility and paralog locus stem-arm normalization). Browser uploads stream to temporary files (default `8 GiB` limit via `MIRAGE_MAX_UPLOAD_BYTES`) and are deleted in a `finally` block. Non-demo runs require explicit data-authorization acknowledgement; `data/demo/HCT116_miRNA.fastq` and `MIRAGE_ALLOW_SERVER_PATH=1` remain disabled unless explicitly opted in by a local operator. See [`DEPLOYMENT_LEGAL_CHECKLIST.md`](DEPLOYMENT_LEGAL_CHECKLIST.md).
- **Preparation vs. Out-of-Sample Evaluation**: Baseline preparation computes multiplicative gene-wise `correction_R = T0_tpm / matched_tpm_1` so **Data A** reconstructs baseline TPM by calibration identity; scientific accuracy is evaluated strictly out-of-sample on perturbed **Data B** using held-fixed `correction_R`, distinguishing DB-unindexed families (`db_unindexed_family`) from unexpressed target sets (`predicted_targets_unexpressed`).
- **Continuous Equilibrium & Discrete `stable_da`**: Default presets solve continuous mass-action / 1D Boltzmann equilibrium (`continuous_langmuir` under unified canonical default `paper_benchmark_v1_25_6`, `loading_competition_only`, `target_depletion_only`), while `matchingMode = "stable_da"` (`presetProfile = "legacy_discrete_stable_da"`) provides exact 1-by-1 dynamic molecule-ranked Gale–Shapley Deferred Acceptance (Gale & Shapley 1962; Hatfield & Milgrom 2005) and `"greedy"` provides a one-pass comparator.

---

## Standalone Clean-Environment Reproduction (`v1.25.6`)

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Run full unit & scientific regression suite in both NumPy and pure-Python modes
python3 -m unittest discover -s tests -v
python3 -c "import sys, unittest; sys.modules['numpy'] = None; res = unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover('tests')); raise SystemExit(0 if res.wasSuccessful() else 1)"

# 2. Build bit-deterministic offline PEP 517 wheel (bundles .npz sidecar, SQL schema, Web UI, & tail .pth server shim)
SOURCE_DATE_EPOCH=1735689600 python3 -m pip wheel --no-deps --no-build-isolation -w dist .

# 3. Regenerate dual-backend counterexample verification manifest & run Dual-Denominator Readiness Gate
python3 scripts/generate_counterexample_verification.py
python3 scripts/evaluate_goal_criteria.py
```

When tagging a Git release (keeping third-party downloads and `data/reference.sqlite` excluded via `.gitignore`):

```bash
git add pyproject.toml _mirage_build_backend.py MANIFEST.in mirage_core/ server/ public/ scripts/ sql/ tests/ docker/ \
  data/tissues.tsv data/demo_mirna_input.csv data/README.md data/sidecars/ data/validation/ \
  README.md METHOD_DESIGN.md DESIGN_DECISIONS_v1_25_4.md CHANGELOG.md REVISION_ARCHIVE.md RELEASE_NOTES.md \
  CITATION.cff PUBLICATION_GUIDE_JA.md THIRD_PARTY_DATA.md DEPLOYMENT_LEGAL_CHECKLIST.md SERVER_CONFIG.md \
  LICENSE requirements.txt .gitignore .gitattributes
git commit -m "Release MiRAGE v1.25.6"
git tag -a v1.25.6 -m "MiRAGE v1.25.6"
```

---

## Attribution, Citation, & License

- **Third-Party Data Attribution**: MiRAGE uses TargetScanHuman 8.0 miRNA–target predictions, MirGeneDB mature sequence aliases, and Human Protein Atlas tissue RNA expression acquired locally at database-build time from official provider URLs (never bundled with the MIT source and never queried via live external APIs during user analysis; raw context++ scores are not exported in result CSVs). Follow all provider citation and licensing terms in [`THIRD_PARTY_DATA.md`](THIRD_PARTY_DATA.md).
- **Software Citation**: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 1.25.6) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25490597 (Concept DOI for all versions: https://doi.org/10.5281/zenodo.21832889; GitHub repository: https://github.com/tos-gene/MiRAGE; see [`CITATION.cff`](CITATION.cff))
- **License**: MiRAGE source code is released under the [MIT License](LICENSE). Third-party datasets and user inputs/outputs remain subject to their respective providers' or owners' terms.
