# MiRAGE data directory

Tracked public files:

- `tissues.tsv`: tissue-name mapping used when initializing the database.
- `demo_mirna_input.csv`: small synthetic miRBase-shaped input for the local demo. Its `demo` identifiers are not biological records.
- `validation/`: machine-readable dual-backend (`NumPy` and `pure_python`) counterexample verification manifests (`counterexample_verification_v1_19_0.json`, `counterexample_verification_v1_20_0.json`, `counterexample_verification_v1_22_0.json`, `counterexample_verification_v1_22_1.json`) and goal evaluation summary (`goal_evaluation_summary.json`). Contains no raw TargetScan context++ tables, HPA/TCGA expression files, or patient/user data.

Files intentionally excluded by `.gitignore`:

- `reference.sqlite*`: generated reference/demo databases.
- `downloads/`: TargetScan, Human Protein Atlas, and MirGeneDB downloads.
- `results/`: analysis states and result CSVs.
- `demo/`: optional large local FASTQ demos. HCT116 data are not distributed and remain disabled unless the operator explicitly opts in after a terms/provenance review.

Generate a small local demo database with:

```bash
python3 scripts/init_db.py --reset --with-demo-data
```

Generate the production reference database by downloading data from the original providers with:

```bash
python3 scripts/build_reference_db.py --reset --acknowledge-third-party-terms
```
