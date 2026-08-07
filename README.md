# MiRAGE:MicroRNA and RNA matching Algorithm for Global transcriptome evaluator

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21832889.svg)](https://doi.org/10.5281/zenodo.21832889)

MiRAGE is a prototype that normalizes human miRNA expression profiles to TargetScanHuman 8.0's miRBase IDs, ranks them as virtual molecules, matches them to TargetScan targets using tissue-specific mRNA TPM ranks, and exports corrected mRNA TPM CSV files.

This repository contains the public research prototype of MiRAGE, including source code, documentation, synthetic examples, and tests. It does not contain production reference downloads, SQLite databases, the HCT116 FASTQ, user uploads, analysis states, or generated results. Operation as a public service remains subject to the data-use, privacy, security, and deployment requirements described in `DEPLOYMENT_LEGAL_CHECKLIST.md`.

## Files

- `public/index.html`: web UI for miRNA upload and result display
- `server/app.py`: HTTP server and API bridge
- `server/analysis.py`: ranking, matching, and TPM correction engine
- `sql/schema.sql`: SQLite schema
- `scripts/init_db.py`: database initializer
- `scripts/fetch_reference_data.py`: miRBase-ID/TargetScanHuman 8.0 importer with MirGeneDB input compatibility
- `scripts/import_hpa_expression.py`: HPA normal/cancer mRNA expression importer
- `scripts/build_reference_db.py`: production DB build wrapper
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
- `GET /api/config`: tissue list and DB status
- `POST /api/analyze`: miRNA table or read-sequence JSON submission
- `POST /api/analyze-upload`: streaming table/FASTA/FASTQ/gzip/ZIP file submission
- `POST /api/options/mirna-amplification`: optional miRNA weak/strong perturbation using a prior `jobId`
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

For general references to MiRAGE and its latest release, cite: Hara, Toshifumi. *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator*. Zenodo. https://doi.org/10.5281/zenodo.21832889

For analyses performed with version 0.1.0, cite: Hara, Toshifumi. (2026). *MiRAGE: MicroRNA and RNA matching Algorithm for Global transcriptome evaluator* (Version 0.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.21832890

## License

MiRAGE source code is released under the MIT License. Third-party datasets and user inputs/results are not covered by that software license and remain subject to their providers' or owners' terms. See `THIRD_PARTY_DATA.md` before building a production database.

## Result Files

- `corrected_expression.csv`: matched-state TPM and molecule accounting; no original-vs-matched fold analysis is performed
- `delta_data_1.csv`: baseline profile reconstructed by releasing the initial miRNA matching effect
- `match_pairs.csv`: miRNA-mRNA matching trace with TargetScan family and MiRAGE-derived candidate rank; no raw context++ values
- `normalized_mirna.csv`: miRBase-normalized miRNA input and virtual molecule counts
- `matching_diagnostics.csv`: matching-system diagnostics, including proposals, rejections, and blocking-pair check counts
- `data_attribution.csv`: per-job provider, source, role, terms/citation URL, and licence scope

After each basic analysis, the modeled `0.2` loss is added back to every matched molecule and TPM is renormalized from the restored total molecule pool. Fractional TPM-to-virtual-molecule allocation units are retained during this calculation, so integer allocation does not discard low-expression genes. This released baseline is stored temporarily as `deltaData#1` in `analysis_state.json`; the CSV reports its absolute TPM reconstruction error. No `1.5x` or `2x` comparison is performed during the basic analysis.

## Optional Analyses

Jobs created before the miRBase naming migration have MirGeneDB keys in `analysis_state.json` and cannot be reused for optional analyses. Run the basic analysis again; the server rejects legacy jobs instead of mixing the two naming systems.

### Option 1: miRNA Perturbation

Choose a miRBase miRNA and `weak` or `strong`.

- `weak`: selected miRNA expression is set to `100x` its original input value.
- `strong`: selected miRNA expression is set to `1000x` its original input value.
- If the selected miRNA was absent or zero in the input profile, the lowest positive input miRNA expression is used as the baseline.

The tool reruns the same mRNA matching and TPM correction using `deltaData#1` as the mRNA background. The new corrected profile is `deltaData#2`. The CSV compares `deltaData#1` with `deltaData#2` and lists genes changed by at least `1.5x` or `2x`.

### Option 2: 5' isomiR

Choose an original miRBase miRNA and two 5' isomiR entries that have TargetScan default predictions. Each isomiR can be assigned `0-50%` in `10%` increments; the original miRNA receives the remaining percentage.

Three profiles are simulated:

- original miRNA + both 5' isomiRs coexist
- original miRNA absent
- both 5' isomiRs absent

The coexist profile is used as the reference. The two absence profiles are compared against it at `1.5x` and `2x`, producing four logical gene lists merged into one integrated CSV.

## Matching System

The default matching mode is `stable_da`, a many-to-one deferred acceptance system inspired by Gale-Shapley stable matching.

- Applicants: virtual miRNA molecules generated from the whole miRNA expression profile.
- Receivers: genes with capacities equal to their allocated virtual mRNA molecule counts.
- miRNA-side preferences: tissue mRNA expression rank first, then TargetScan weighted context++ strength.
- mRNA-side priorities: TargetScan weighted context++ strength, TargetScan percentile, miRNA abundance, then miRNA molecule rank.
- Capacity rule: each accepted match consumes one virtual mRNA molecule from that gene.
- RISC-active pool: by default, only the top `50%` of ranked virtual miRNA molecules are used for matching, reflecting that total miRNA abundance is not identical to AGO/RISC-loaded functional abundance.

The older one-pass rank method remains available as `greedy` for comparison.

References for the matching-theory basis:

- Gale D, Shapley LS. College admissions and the stability of marriage. *American Mathematical Monthly* 1962. `https://www.jstor.org/stable/2312726`
- Hatfield JW, Milgrom PR. Matching with contracts. *American Economic Review* 2005. `https://doi.org/10.1257/0002828054825466`

## Model Note

The correction is calculated on the full virtual mRNA molecule pool.

1. Sum the reference mRNA TPM values and allocate integer virtual molecules to each gene for matching capacity. Retain the fractional allocation units for TPM reconstruction.
2. Sum the input miRNA values and allocate virtual miRNA molecules.
3. Rank the virtual miRNA molecules and pass only the configured RISC-active fraction, default `50%`, to the matching system.
4. Each matched mRNA molecule is removed from future matching and contributes `0.8` molecule units after matching.
5. After all matching is complete, corrected TPM is recalculated from the reduced total mRNA pool:

```text
baseline_units_gene = original_tpm_gene / sum(original_tpm_all_genes) * virtual_molecule_total
matched_units_gene = baseline_units_gene - 0.2 * matched_count_gene
matched_tpm_gene = matched_units_gene / sum(matched_units_all_genes) * sum(original_tpm_all_genes)
```

6. Release the initial modeled effect to construct `deltaData#1`:

```text
released_units_gene = matched_units_gene + 0.2 * matched_count_gene
deltaData1_tpm_gene = released_units_gene / sum(released_units_all_genes) * sum(original_tpm_all_genes)
```

7. Apply the selected miRNA amplification with the same matching and RISC-active settings to produce `deltaData#2`. Only `deltaData#1` versus `deltaData#2` is evaluated at `1.5x` and `2x`.

The `50%` active-miRNA default is a conservative modeling parameter, not a universal biological constant. The UI allows `25%`, `50%`, `75%`, and `100%` so publication analyses can report sensitivity to AGO/RISC loading assumptions.
