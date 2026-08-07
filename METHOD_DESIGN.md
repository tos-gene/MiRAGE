# MiRAGE Method Design: Stable Profile-Wide miRNA-mRNA Matching

This tool is designed around a profile-wide matching model rather than independent miRNA-target lookup.

## Core Idea

Each input miRNA profile is converted into a ranked population of virtual miRNA molecules. Each tissue-specific mRNA profile is converted into a finite pool of virtual mRNA molecules. TargetScan defines the admissible edges between miRNA families and genes, but the final target assignment is solved as a many-to-one matching market.

All miRNA identifiers in model state and outputs use the human miRBase IDs supplied by TargetScanHuman 8.0 (for example, `hsa-miR-21-5p`). Each ID is joined directly to its TargetScan family before predictions are loaded. MirGeneDB identifiers and sequences are accepted only through a separate compatibility map and are converted before matching.

This creates a cell-context model with three coupled constraints:

- miRNA abundance determines how often each miRNA can participate.
- Tissue mRNA abundance determines how many target molecules are available.
- TargetScan strength restricts and prioritizes feasible biological interactions.

## Reference-data boundary

TargetScan supplies an external prediction dataset; MiRAGE does not claim those predictions or scores as an original algorithm. The importer stores family membership and prediction records in `targetscan_family_member` and `target_prediction`. The original MiRAGE logic in `server/analysis.py` then constructs virtual molecule populations, preference orders, receiver capacities, deferred-acceptance assignments, and expression corrections.

Raw context++ score values are used internally from the operator's local database but are not exported in standard result CSVs. `match_pairs.csv` reports the TargetScan family and a MiRAGE-derived candidate rank, while `data_attribution.csv` records provider provenance. PCT is not imported in the current schema or importer. Provider downloads and production databases are excluded from the public source package.

## Default Algorithm: Stable DA

The default `stable_da` mode uses a many-to-one deferred acceptance system.

### Applicants

Virtual miRNA molecules generated from the input profile.

### Receivers

Genes with capacities equal to their allocated virtual mRNA molecule counts.

### miRNA Preferences

Each miRNA molecule ranks admissible genes by:

1. Higher tissue mRNA expression rank.
2. Stronger TargetScan weighted context++ score.
3. Higher TargetScan weighted context++ percentile.
4. Gene symbol as a deterministic final tie-break.

### mRNA Priorities

Each gene ranks miRNA applicants by:

1. Stronger TargetScan weighted context++ score for that gene-miRNA family pair.
2. Higher TargetScan weighted context++ percentile.
3. Higher input miRNA abundance.
4. Earlier miRNA molecule rank.
5. Deterministic seeded tie-break.

### Matching Process

1. The ranked virtual miRNA stream is trimmed to the configured RISC-active fraction, default `50%`.
2. Each unmatched active miRNA molecule proposes to its highest-ranked remaining target gene.
3. A gene accepts proposals up to its virtual mRNA capacity.
4. If over capacity, the gene keeps its highest-priority miRNA molecules and rejects the rest.
5. Rejected miRNA molecules propose to their next target.
6. The process stops when no unmatched active miRNA molecule has an untried target.

The result is a stable matching under the declared preferences and capacities. The tool exports `matching_diagnostics.csv` with proposal, rejection, saturation, and blocking-pair check counts.

## RISC-Active miRNA Fraction

Total miRNA abundance is not assumed to equal functional RISC-loaded abundance. RISC formation depends on Argonaute availability, loading efficiency, strand selection, degradation, and competition among small RNAs. Therefore, the default model uses only the top `50%` of the ranked virtual miRNA molecules as the active pool.

The exact active fraction should be treated as a tunable biological assumption. Publication-grade analyses should report sensitivity at `25%`, `50%`, `75%`, and `100%`, and, where possible, calibrate the parameter using AGO-IP/small RNA-seq or miRNA perturbation-qPCR datasets.

## Expression Correction

Each accepted miRNA-mRNA pair reduces one matched virtual mRNA molecule to `0.8` molecule units. Integer virtual counts remain the matching capacities, while fractional TPM allocation units are retained for expression reconstruction so low-expression genes are not lost through rounding:

```text
baseline_units_gene = original_tpm_gene / sum(original_tpm_all_genes) * virtual_molecule_total
matched_units_gene = baseline_units_gene - 0.2 * matched_count_gene
matched_tpm_gene = matched_units_gene / sum(matched_units_all_genes) * sum(original_tpm_all_genes)
```

The basic analysis does not perform a fold-change comparison against the original mRNA profile. Instead, it releases the modeled initial effect:

```text
released_units_gene = matched_units_gene + 0.2 * matched_count_gene
deltaData1_tpm_gene = released_units_gene / sum(released_units_all_genes) * sum(original_tpm_all_genes)
```

This reconstructed profile is stored as `deltaData#1`. The selected miRNA perturbation is then matched using `deltaData#1` as the background to produce `deltaData#2`; only these two states are compared at `1.5x` and `2x`.

## Optional Analyses

### miRNA Perturbation

The user can select any canonical miRBase miRNA and simulate a weak (`100x`) or strong (`1000x`) increase in expression. If the selected miRNA is absent from the original input profile, the lowest positive miRNA expression in the input profile is used as the baseline. The full stable matching and TPM correction pipeline is rerun to create `deltaData#2`, which is compared against `deltaData#1`.

### 5' isomiR Scenario

The user selects an original miRNA and two TargetScan-registered 5' isomiR entries. The original miRNA expression is split across the original miRNA and the two isomiRs according to user-selected 10% increments up to 50% for each isomiR.

Three profile-wide matchings are run:

- original miRNA and both 5' isomiRs coexist
- original miRNA is absent
- both 5' isomiRs are absent

The coexist condition is the reference. The two absence conditions are compared at `1.5x` and `2x`; the four logical gene lists are merged into one integrated CSV.

## Why This Is Different

Most miRNA target web tools rank targets per miRNA or annotate target lists. This design treats the whole miRNA profile and whole tissue transcriptome as a coupled market. A target gene is not simply "predicted"; it has finite molecular availability and can reject lower-priority miRNA pressure when stronger or more context-relevant miRNAs compete for the same expressed target pool.

## Publication-Grade Validation Plan

- Compare predicted corrected expression with matched miRNA/mRNA perturbation datasets.
- Benchmark against per-miRNA TargetScan ranking, greedy assignment, and expression-only controls.
- Report stability diagnostics, sensitivity to molecule pool size, and sensitivity to random tie seeds.
- Validate tissue specificity by testing whether tissue-matched mRNA profiles outperform mismatched profiles.
- Add downloadable reproducibility bundles with DB version, source URLs, parameters, and matching diagnostics.

## Theory References

- Gale D, Shapley LS. College admissions and the stability of marriage. *American Mathematical Monthly* 1962. `https://www.jstor.org/stable/2312726`
- Hatfield JW, Milgrom PR. Matching with contracts. *American Economic Review* 2005. `https://doi.org/10.1257/0002828054825466`
