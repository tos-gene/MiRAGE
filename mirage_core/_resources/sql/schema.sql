PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS tissue_catalog (
  tissue_code TEXT PRIMARY KEY,
  display_name TEXT NOT NULL,
  hpa_normal_name TEXT NOT NULL,
  hpa_cancer_name TEXT NOT NULL,
  display_order INTEGER NOT NULL DEFAULT 0,
  notes TEXT
);

CREATE TABLE IF NOT EXISTS mirna_catalog (
  canonical_name TEXT PRIMARY KEY,
  sequence TEXT,
  arm TEXT,
  source TEXT NOT NULL DEFAULT 'miRBase via TargetScanHuman 8.0',
  imported_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP
);

CREATE TABLE IF NOT EXISTS mirna_name_map (
  alias_key TEXT PRIMARY KEY,
  canonical_name TEXT NOT NULL REFERENCES mirna_catalog(canonical_name) ON DELETE CASCADE,
  original_alias TEXT NOT NULL,
  source TEXT NOT NULL DEFAULT 'miRBase via TargetScanHuman 8.0'
);

-- MirGeneDB identifiers are accepted as legacy input aliases only.  A separate
-- many-to-many table is required because one curated mature sequence can map
-- to more than one miRBase mature ID.
CREATE TABLE IF NOT EXISTS mirna_legacy_name_map (
  alias_key TEXT NOT NULL,
  canonical_name TEXT NOT NULL REFERENCES mirna_catalog(canonical_name) ON DELETE CASCADE,
  original_alias TEXT NOT NULL,
  source TEXT NOT NULL DEFAULT 'MirGeneDB 3.0 compatibility alias',
  PRIMARY KEY (alias_key, canonical_name)
);

-- Keep sequence provenance separate from the canonical miRBase catalog.
-- This retains compatibility with MirGeneDB-derived FASTQ/FASTA inputs without
-- making a MirGeneDB gene identifier the displayed/output identifier.
CREATE TABLE IF NOT EXISTS mirna_sequence_map (
  sequence TEXT NOT NULL,
  canonical_name TEXT NOT NULL REFERENCES mirna_catalog(canonical_name) ON DELETE CASCADE,
  source TEXT NOT NULL,
  PRIMARY KEY (sequence, canonical_name, source)
);

CREATE INDEX IF NOT EXISTS idx_mirna_sequence_map_sequence
ON mirna_sequence_map(sequence);

CREATE TABLE IF NOT EXISTS targetscan_family_member (
  canonical_name TEXT NOT NULL,
  targetscan_family TEXT NOT NULL,
  source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
  PRIMARY KEY (canonical_name, targetscan_family)
);

CREATE TABLE IF NOT EXISTS target_prediction (
  targetscan_family TEXT NOT NULL,
  gene_symbol TEXT NOT NULL,
  context_score REAL,
  context_score_percentile REAL,
  weighted_context_score REAL,
  weighted_context_score_percentile REAL,
  agarwal_cwcs REAL,
  site_count INTEGER NOT NULL DEFAULT 1,
  representative_transcript_id TEXT NOT NULL DEFAULT '',
  site_type_summary TEXT NOT NULL DEFAULT '',
  utr_span TEXT NOT NULL DEFAULT '',
  mean_isoform_ratio REAL NOT NULL DEFAULT 1.0,
  source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
  PRIMARY KEY (targetscan_family, gene_symbol)
);

CREATE INDEX IF NOT EXISTS idx_target_prediction_gene
ON target_prediction(gene_symbol);

CREATE TABLE IF NOT EXISTS target_transcript_prediction (
  targetscan_family TEXT NOT NULL,
  transcript_id TEXT NOT NULL,
  gene_symbol TEXT NOT NULL,
  context_score REAL,
  weighted_context_score REAL,
  agarwal_cwcs REAL,
  site_count INTEGER NOT NULL DEFAULT 1,
  site_type_summary TEXT NOT NULL DEFAULT '',
  utr_span TEXT NOT NULL DEFAULT '',
  mean_isoform_ratio REAL NOT NULL DEFAULT 1.0,
  source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
  PRIMARY KEY (targetscan_family, transcript_id, gene_symbol)
);

CREATE INDEX IF NOT EXISTS idx_target_transcript_prediction_gene
ON target_transcript_prediction(gene_symbol);

CREATE TABLE IF NOT EXISTS target_physical_site (
  gene_symbol TEXT NOT NULL,
  transcript_id TEXT NOT NULL,
  utr_start INTEGER NOT NULL,
  utr_end INTEGER NOT NULL,
  default_site_air REAL NOT NULL DEFAULT 1.0,
  air_source TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted',
  air_rounding_uncertainty REAL NOT NULL DEFAULT 0.0,
  source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
  PRIMARY KEY (gene_symbol, transcript_id, utr_start, utr_end)
);

CREATE INDEX IF NOT EXISTS idx_target_physical_site_gene
ON target_physical_site(gene_symbol);

CREATE TABLE IF NOT EXISTS target_binding_site (
  targetscan_family TEXT NOT NULL,
  gene_symbol TEXT NOT NULL,
  transcript_id TEXT NOT NULL,
  utr_start INTEGER NOT NULL,
  utr_end INTEGER NOT NULL,
  site_type TEXT NOT NULL DEFAULT '',
  context_score REAL NOT NULL,
  weighted_context_score REAL NOT NULL,
  default_site_air REAL NOT NULL DEFAULT 1.0,
  air_source TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted',
  air_rounding_uncertainty REAL NOT NULL DEFAULT 0.0,
  predicted_ln_kd REAL,
  source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
  PRIMARY KEY (targetscan_family, gene_symbol, transcript_id, utr_start, utr_end)
);

CREATE INDEX IF NOT EXISTS idx_target_binding_site_fam_gene
ON target_binding_site(targetscan_family, gene_symbol);

CREATE INDEX IF NOT EXISTS idx_target_binding_site_gene_coord
ON target_binding_site(gene_symbol, utr_start, utr_end);

CREATE TABLE IF NOT EXISTS target_guide_binding_site (
  canonical_name TEXT NOT NULL,
  targetscan_family TEXT NOT NULL,
  gene_symbol TEXT NOT NULL,
  transcript_id TEXT NOT NULL,
  utr_start INTEGER NOT NULL,
  utr_end INTEGER NOT NULL,
  site_type TEXT NOT NULL DEFAULT '',
  context_score REAL NOT NULL,
  weighted_context_score REAL NOT NULL,
  default_site_air REAL NOT NULL DEFAULT 1.0,
  air_source TEXT NOT NULL DEFAULT 'targetscan_expm1_inverted',
  air_rounding_uncertainty REAL NOT NULL DEFAULT 0.0,
  predicted_ln_kd REAL,
  affinity_source TEXT NOT NULL DEFAULT 'targetscan_kd_biochemical',
  source TEXT NOT NULL DEFAULT 'TargetScanHuman 8.0',
  PRIMARY KEY (canonical_name, gene_symbol, transcript_id, utr_start, utr_end)
);

CREATE INDEX IF NOT EXISTS idx_target_guide_binding_site_mirna_gene
ON target_guide_binding_site(canonical_name, gene_symbol);

CREATE INDEX IF NOT EXISTS idx_target_guide_binding_site_gene_coord
ON target_guide_binding_site(gene_symbol, utr_start, utr_end);

CREATE TABLE IF NOT EXISTS expression_profile (
  profile_id INTEGER PRIMARY KEY AUTOINCREMENT,
  tissue_code TEXT NOT NULL REFERENCES tissue_catalog(tissue_code),
  condition TEXT NOT NULL CHECK (condition IN ('normal', 'cancer')),
  source_name TEXT NOT NULL,
  source_url TEXT,
  molecule_total INTEGER NOT NULL DEFAULT 100000,
  gene_count INTEGER NOT NULL DEFAULT 0,
  imported_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
  UNIQUE (tissue_code, condition)
);

CREATE TABLE IF NOT EXISTS mrna_expression (
  profile_id INTEGER NOT NULL REFERENCES expression_profile(profile_id) ON DELETE CASCADE,
  gene_symbol TEXT NOT NULL,
  tpm REAL NOT NULL,
  virtual_count INTEGER NOT NULL DEFAULT 0,
  expression_rank INTEGER,
  PRIMARY KEY (profile_id, gene_symbol)
);

CREATE INDEX IF NOT EXISTS idx_mrna_expression_profile_rank
ON mrna_expression(profile_id, expression_rank);

CREATE TABLE IF NOT EXISTS analysis_job (
  job_id TEXT PRIMARY KEY,
  tissue_code TEXT NOT NULL,
  condition TEXT NOT NULL,
  input_type TEXT NOT NULL,
  status TEXT NOT NULL,
  warning_count INTEGER NOT NULL DEFAULT 0,
  matched_pairs INTEGER NOT NULL DEFAULT 0,
  created_at TEXT NOT NULL DEFAULT CURRENT_TIMESTAMP,
  completed_at TEXT,
  result_dir TEXT
);
