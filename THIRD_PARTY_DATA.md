# MiRAGE third-party data boundary and legal status

This document separates MiRAGE source code from reference datasets used by an operator. It is a technical compliance record, not legal advice or a warranty that every intended deployment is lawful.

## Design boundary

- The MIT License covers only original MiRAGE source code and documentation.
- No production TargetScan, HPA/TCGA, MirGeneDB, miRBase, SRA, user-uploaded, or generated analysis data belongs in the GitHub publication folder.
- `scripts/fetch_reference_data.py` and `scripts/import_hpa_expression.py` are operator-run importers. They download provider files from official URLs only after the operator supplies `--acknowledge-third-party-terms`, record URL/SHA-256/size/timestamps in local `.source.json` manifests, then build a local SQLite database excluded by `.gitignore`. This is build-time acquisition, not a live TargetScan API.
- TargetScan data are stored in the separate `targetscan_family_member`, `target_prediction`, `target_transcript_prediction`, `target_physical_site`, `target_binding_site`, and `target_guide_binding_site` tables inside the operator's local `data/reference.sqlite` (`PRAGMA query_only = ON`, byte-for-byte immutable). MiRAGE's original stoichiometric equilibrium, 1D Boltzmann transfer-matrix cooperativity, counterfactual perturbation, reverse deconvolution, and expression-correction processing is implemented in `mirage_core/` (and re-exported via `server/analysis.py`) and reads those tables as read-only reference input.
- The wheel-packaged zero-pickle biophysical sidecar (`data/sidecars/mirage_biophysical_atlas_v1_25_0.npz`, `allow_pickle=False`, `< 200 KB`) contains **only** aggregate summary priors and regression slopes—zero raw TargetScan context++ rows, zero HPA/TCGA patient records, and zero perturbation RNA-seq training labels (`perturbationRnaSeqLabelsUsed = 0`):
  - `S1`: row-stochastic human 3'UTR dinucleotide Markov 7mer non-conserved seed-sponge capacities normalized to `reference_mean_utr_length_nt = 1812.4 nt` (spliced RefSeq `hg38_refFlat` longest coding 3'UTR lengths across `18,984` human genes).
  - `S2`: literature-derived tissue/cell-line cytoplasmic volumes, `AGO2:mRNA` stoichiometry priors (`HeLa`, `HEK293T`, `HepG2`, `K562`, and 15 tissues), and `LINEAGE_MIRNA_ATLAS_PRIORS` for single-cell `AnnData` workflows lacking paired small-RNA-seq.
  - `S3`: 3-parameter unsupervised static bivariate OLS coefficients (`context_score ~ 1 + predicted_ln_kd + ln(L_UTR_true)`, centered at `0.55`) per canonical site type (`8mer`, `7mer-m8`, `7mer-A1`, `6mer`).
  - `S4`: `152` deduplicated MRE-free SLAM-seq/TimeLapse-seq basal human mRNA half-lives + sequence-length prior.
  - `S5`: curated signed direct human TF-to-target edges (`CollecTRI` / `DoRothEA-A` / `TRRUST`, separating generic pan-tissue edges from lineage-specific literature edges).
- Raw TargetScan context++ scores and percentiles remain in the operator's local database and are not included in the standard result CSV downloads. `match_pairs.csv` identifies the TargetScan family and exports the MiRAGE-derived candidate rank. PCT is not imported by the current implementation.
- Every result bundle includes `data_attribution.csv` so the reference providers and applicable terms remain visible downstream.

## Data-source decisions

| Source | Role and acquisition | GitHub bundle | Current decision | Conditions that still apply |
| --- | --- | --- | --- | --- |
| TargetScanHuman 8.0 | Family membership, mature sequences, default target eligibility, context++ scores; downloaded from fixed official Release 8.0 URLs by the operator | No | Source-code release is technically separated. Research operation is conditional. | TargetScan's FAQ permits research use and display with citation. It is not an explicit general-purpose or commercial redistribution licence. Obtain written confirmation before a public/commercial service outside the stated research use, and do not publish the downloaded files or local DB. |
| Human Protein Atlas | Normal and cancer RNA expression; downloaded from HPA by the operator | No | Conditional on attribution and upstream terms | HPA copyrightable database content is CC BY 4.0. HPA integrates third-party data whose conditions are not replaced by HPA's licence. Preserve HPA attribution and check the source named for each profile. |
| TCGA/GDC-derived cancer expression | Incorporated through HPA cancer RNA data | No | Open aggregate use is conditional; controlled data are prohibited from this prototype | Follow GDC acknowledgement and no-reidentification rules. Controlled-access data require dbGaP authorization and the applicable Data Use Certification/Agreement; the public prototype is not designed to receive them. |
| miRBase | Canonical miRNA nomenclature represented in the TargetScan family file | No separate dump | Compatible with source publication | The official miRBase LICENSE places miRBase data in the public domain. Cite the relevant miRBase release/publication for scientific provenance. |
| MirGeneDB 3.0 | Optional legacy-name/read-sequence compatibility, converted to miRBase IDs before matching | No | Compatible with source publication | The MirGeneDB publication states that all MirGeneDB data are available under CC0. Cite the database/publication. MirGeneDB names are never canonical MiRAGE outputs. |
| HCT116 FASTQ, SRA accession SRR5689179 | Optional local demonstration input | No | Disabled by default; not cleared for public redistribution | NCBI generally does not restrict molecular data itself, but it cannot transfer any submitter or jurisdictional rights. Record sample provenance and study terms before enabling with `MIRAGE_ENABLE_HCT116_DEMO=1`; never copy the FASTQ into the public folder. |
| User uploads and generated results | User-supplied CSV/FASTA/FASTQ/archives and derived profiles | No | Rights cannot be pre-cleared by the repository | The submitter must have authority to use the data. The UI/API requires an acknowledgement and rejects non-demo analysis without it. Do not submit patient-identifiable, controlled-access, confidential, or contract-restricted data to an unauthenticated deployment. |

## Official terms and provenance links

- TargetScan Release 8 FAQ, research use and citation: <https://www.targetscan.org/faqs.Release_8.html>
- TargetScanHuman 8.0: <https://www.targetscan.org/vert_80/>
- Human Protein Atlas licence: <https://www.proteinatlas.org/about/licence>
- Human Protein Atlas downloads: <https://www.proteinatlas.org/about/download>
- GDC data policies: <https://gdc.cancer.gov/about-gdc/gdc-policies>
- GDC analysis policies: <https://gdc.cancer.gov/analyze-data/data-analysis-policies>
- miRBase LICENSE: <https://www.mirbase.org/download/CURRENT/LICENSE/>
- MirGeneDB download page: <https://mirgenedb.org/download>
- MirGeneDB 2.0 paper describing CC0 availability: <https://pmc.ncbi.nlm.nih.gov/articles/PMC6943042/>
- NCBI data-use policies: <https://www.ncbi.nlm.nih.gov/home/about/policies/>

## Publication and deployment gates

The separated GitHub source candidate can be published after the repository owner's institutional IP review and final secret/data scan. A public research web service is a different release decision and is **not fully cleared** by this repository alone. Before deployment, the operator must:

1. limit TargetScan-backed operation to the research use described by TargetScan or obtain written permission for the intended public/commercial scope;
2. publish operator identity/contact, terms of use, a privacy notice, result-retention/deletion rules, and provider citations;
3. use HTTPS and appropriate access control, and prohibit sensitive/controlled uploads unless ethics approval, participant consent, DUAs, security, and incident procedures cover them;
4. keep reference downloads, SQLite databases, HCT116 FASTQ, user inputs, result folders, and analysis state out of Git/GitHub;
5. record exact provider versions, source URLs, retrieval dates, citations, and any applicable study-level terms for each production build.
