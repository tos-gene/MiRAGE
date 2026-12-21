from __future__ import annotations

import base64
import contextlib
import csv
import gzip
import hashlib
import heapq
import inspect
import io
import itertools
import json
import math
import os
import random
import re
import sqlite3
import sys
import threading
import uuid
import zlib
from zipfile import BadZipFile, ZipFile
from collections import Counter, deque
from collections.abc import Iterator
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

try:
    import numpy as np  # type: ignore
    HAS_NUMPY = True
except ImportError:  # pragma: no cover
    np = None  # type: ignore
    HAS_NUMPY = False

NAME_HEADERS = {
    "mirna",
    "mirna_name",
    "mirna id",
    "mirna_id",
    "name",
    "id",
    "gene",
    "gene_symbol",
}

RNA_GENE_HEADERS = {
    "gene",
    "gene_symbol",
    "genesymbol",
    "gene symbol",
    "gene_name",
    "genename",
    "gene name",
    "symbol",
    "hgnc_symbol",
    "id",
    "name",
    "gene_id",
    "gene id",
}

VALUE_HEADERS = {
    "expression",
    "value",
    "count",
    "counts",
    "read_count",
    "reads",
    "numreads",
    "expected_count",
    "rpm",
    "tpm",
    "fpkm",
    "rpkm",
    "cpm",
    "signal",
    "intensity",
}

RAW_COUNT_HEADERS = {"count", "counts", "read_count", "reads", "numreads", "expected_count", "raw_counts", "raw_count"}
CPM_HEADERS = {"cpm", "rpm"}
LENGTH_NORM_HEADERS = {"fpkm", "rpkm"}
GENERIC_MOLAR_HEADERS = {"expression", "value", "signal", "intensity"}
LENGTH_HEADERS = {
    "effective_length",
    "effectivelength",
    "eff_length",
    "efflength",
    "transcript_length",
    "gene_length",
    "length",
    "len",
}
RNA_GENE_HEADERS_PRIORITY = (
    "gene_symbol",
    "genesymbol",
    "gene symbol",
    "hgnc_symbol",
    "symbol",
    "gene_name",
    "genename",
    "gene name",
    "gene",
    "gene_id",
    "gene id",
    "name",
    "id",
)

JOB_ID_RE = re.compile(r"^[a-f0-9]{32}$")
RESULT_FILENAME_RE = re.compile(r"^[A-Za-z0-9_.-]{1,180}\.(?:csv|json)$")

class JobCancelledError(RuntimeError):
    """Raised when an async job receives a cooperative cancellation signal (`E-02`)."""

_CANCEL_TLS = threading.local()
_MIRNA_SEQ_MAP_CACHE_LOCK = threading.Lock()
_MIRNA_SEQ_MAP_CACHE: dict[str, dict[str, str]] = {}
_REVERSE_PRED_CACHE_LOCK = threading.Lock()
_REVERSE_PRED_CACHE: dict[tuple[str, bool], tuple[dict[str, list[str]], list[dict[str, Any]]]] = {}

def set_current_thread_cancel_event(ev: threading.Event | None) -> None:
    _CANCEL_TLS.cancel_event = ev

def set_current_process_cancel_flag_path(flag_path: Path | None) -> None:
    _CANCEL_TLS.cancel_flag_path = flag_path
    _CANCEL_TLS.cancel_check_counter = 0

def check_cooperative_cancel() -> None:
    ev = getattr(_CANCEL_TLS, "cancel_event", None)
    if ev is not None and ev.is_set():
        raise JobCancelledError("Async job cancelled by user request.")
    flag_p = getattr(_CANCEL_TLS, "cancel_flag_path", None)
    if flag_p is not None:
        cnt = int(getattr(_CANCEL_TLS, "cancel_check_counter", 0)) + 1
        _CANCEL_TLS.cancel_check_counter = cnt
        if (cnt & 7) == 1 and flag_p.exists():
            raise JobCancelledError("Async worker job cancelled by user request.")

def get_cached_mirna_sequences_by_canonical(conn: sqlite3.Connection, db_hash: str | None = None) -> dict[str, str]:
    """O(1) cached `canonical_name -> RNA sequence` lookup keyed by `dbContentHash` (`E-04`)."""
    if db_hash:
        with _MIRNA_SEQ_MAP_CACHE_LOCK:
            hit = _MIRNA_SEQ_MAP_CACHE.get(db_hash)
        if hit is not None:
            return hit
    rows = conn.execute("SELECT canonical_name, sequence FROM mirna_catalog WHERE sequence IS NOT NULL AND sequence != ''").fetchall()
    out = {str(r[0]): str(r[1]).upper().replace("T", "U") for r in rows if r[0] and r[1]}
    if db_hash:
        with _MIRNA_SEQ_MAP_CACHE_LOCK:
            if len(_MIRNA_SEQ_MAP_CACHE) >= 8:
                _MIRNA_SEQ_MAP_CACHE.clear()
            _MIRNA_SEQ_MAP_CACHE[db_hash] = out
    return out
CSV_FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")
MAX_MIRNA_INPUT_ROWS = 200_000
MAX_RNA_INPUT_ROWS = 500_000
MAX_MIRNA_MOLECULES = 200_000
MAX_MRNA_MOLECULES = 2_000_000
MAX_RANDOM_SEED = 2**32 - 1
MIN_SEQUENCE_MATCH_LENGTH = 18
MAX_SEQUENCE_LINE_CHARS = 1_000_000
MAX_SEQUENCE_ASSIGNMENT_CACHE = 250_000
MAX_INLINE_DECOMPRESSED_BYTES = 128 * 1024 * 1024
MAX_ARCHIVE_MEMBERS = 2_000
MAX_ARCHIVE_UNCOMPRESSED_BYTES = 20 * 1024 * 1024 * 1024
ROOT_DIR = Path(__file__).resolve().parents[1]
DEMO_HCT116_FASTQ = "HCT116_miRNA.fastq"
DEMO_INPUTS = {
    DEMO_HCT116_FASTQ: ROOT_DIR / "data" / "demo" / DEMO_HCT116_FASTQ,
}
from mirage_core import (
    ANALYSIS_STATE_SCHEMA_VERSION,
    CODE_PROVENANCE_VERSION,
    MODEL_VERSION,
)
from mirage_core.atlas_sidecar import (
    compute_nonconserved_seed_sponge_params,
    estimate_free_ago2_concentration_pm,
    get_biophysical_sidecar_atlas,
    resolve_effective_stoichiometry_ratio,
)
from mirage_core.biophysics import (
    CALIBRATED_DEGRADATION_GAIN,
    CALIBRATED_FREE_AGO2_ACTIVITY_SCALE,
    CALIBRATED_DEGRADATION_GAIN,
    CALIBRATED_INDIRECT_GAIN,
    COOPERATIVE_CLOSE_SITE_MODES,
    COOP_CATALYTIC_BURST_BOLTZMANN,
    COOP_CATALYTIC_BURST_PROXIMATE,
    DEFAULT_AGO2_FOOTPRINT_NT,
    DEFAULT_CDS_DECOY_DEMAND_FRACTION,
    DEFAULT_COOP_STERIC_CLASH_NT,
    HUMAN_ENDOGENOUS_TDMD_TRIGGERS,
    apply_pre_steady_state_relaxation,
    calibrate_gene_channels,
    calibrate_perturbation_log2fc,
    compile_batched_coop_newton_plan,
    compile_transfer_matrix_topology,
    update_batched_coop_newton_plan_masses,
    compute_cds_decoy_demand_params,
    compute_emergent_specificity_sweet_spot,
    compute_fractional_derepression_eta,
    compute_local_accessibility_multiplier,
    compute_orthogonal_post_binding_efficacy,
    cooperative_boltzmann_factor,
    exact_adjacent_pair_cooccupancy_from_marginals,
    decompose_calibrated_channels,
    detect_tdmd_susceptible_pairing,
    eval_batched_coop_newton_step,
    eval_cooperative_transfer_matrix,
    eval_cooperative_transfer_matrix_with_adjacent_pairs,
    eval_subpop_all_marginal_ba_ratios,
    evaluate_two_stage_biophysical_audit,
    resolve_effective_steric_clash_gap_nt,
    resolve_interaction_horizon_nt,
)
from mirage_core.coupled_isoform_fast import solve_single_gene_coupled_isoform_fast
from mirage_core.disambiguation import (
    compute_guide_titration_and_discordant_sensors,
    compute_zero_site_blind_spot_summary,
    design_collinear_subspace_disambiguation,
)
from mirage_core.dose_nlme import (
    evaluate_de_deadlocked_lodo_cv,
    fit_donor_log_ec50_blup,
    invert_donor_nlme_dose_nm,
)
from mirage_core.equilibrium import (
    _SparseCsrTfMatrix,
    build_compact_equilibrium_vector_summary,
    exact_masked_tf_corr_blas,
    prioritize_all_genes_without_alpha_truncation,
    vectorized_tf_interval_bounds,
    woodbury_rank1_free_guide_shift,
)
from mirage_core.io_sqlite import (
    compute_clean_sqlite_file_sha256,
    get_cached_api_config,
    get_cached_hash_for_clean_readonly_conn,
    get_mirna_to_families_map,
    lookup_persistent_refdb_hash_by_file_sha256,
    record_cached_hash_for_clean_file,
    set_cached_api_config,
    store_persistent_refdb_hash_by_file_sha256,
)
from mirage_core.site_store_csr import (
    save_and_mmap_csr_site_bundle,
    try_load_csr_mmap_site_bundle,
)
from mirage_core.mediation import (
    audit_non_intact_arm_assays,
    compute_mediated_fraction_delta_and_fieller,
    estimate_joint_batch_adjusted_arm_means,
    student_t_crit_975_continuous,
)
from mirage_core.presets import (
    CALIBRATION_COEFFICIENT_PROVENANCE,
    DEFAULT_CANONICAL_PRESET_ID,
    PAPER_SIDECAR_REQUIRED_PRESETS,
    SIGNATURE_DISCOVERY_SHOWCASES,
    V1_23_4_UNIFIED_SIDECAR_PRESET,
    V1_23_5_CANONICAL_PRESET,
    V1_23_CALIBRATED_PRESET,
    V1_24_0_CANONICAL_PRESET,
    V1_24_1_CANONICAL_PRESET,
    V1_24_1_LINEAGE_STOICH_PRESET,
    V1_25_0_CANONICAL_PRESET,
    V1_25_0_LINEAGE_STOICH_PRESET,
    V1_25_1_CANONICAL_PRESET,
    V1_25_1_LINEAGE_STOICH_PRESET,
    V1_25_2_CANONICAL_PRESET,
    V1_25_2_LINEAGE_STOICH_PRESET,
    V1_25_3_CANONICAL_PRESET,
    V1_25_3_LINEAGE_STOICH_PRESET,
    V1_25_6_CANONICAL_PRESET,
    V1_25_5_CANONICAL_PRESET,
    V1_25_6_LINEAGE_STOICH_PRESET,
    V1_25_5_LINEAGE_STOICH_PRESET,
    V1_25_4_CANONICAL_PRESET,
    V1_25_4_LINEAGE_STOICH_PRESET,
)
from mirage_core.protocol_card import build_wetlab_protocol_card, design_apa_witness_qpcr_assay
from mirage_core.reverse_inference import (
    build_group_orthonormal_subspace_bases,
    chi2_to_equiv_abs_z,
    cluster_collinear_eigen_subspaces,
    eigh_symmetric_dense,
    eval_fwl_consistent_permutation_z_matrix,
    log_chi2_upper_tail_p,
    norm_isf_one_sided_from_log_p,
)

MIRNA_NAMING_SCHEME = "miRBase/TargetScanHuman-8.0"
ACTIVE_SITE_AVAILABILITY_MIN = 1e-6
MAX_REVERSE_PERMUTATIONS = 2_000
MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES = 8
VALID_MATCHING_MODES: frozenset[str] = frozenset(
    {
        "stable_da",
        "greedy",
        "continuous_langmuir",
        "loading_competition_only",
        "target_depletion_only",
        "no_competition",
    }
)
VALID_SITE_OVERLAP_MODES: frozenset[str] = frozenset({"competitive", "exact_coordinate_only", "independent"})
VALID_CONTINUOUS_SURVIVAL_FORMULAS: frozenset[str] = frozenset(
    {
        "additive_log_efficacy",
        "multiplicative_destabilization",
        "steady_state_kinetic_rate",
        "coupled_steady_state_kinetic",
    }
)
DEFAULT_CONTINUOUS_SURVIVAL_FORMULA = "additive_log_efficacy"
VALID_POST_BINDING_EFFICACY_MODES: frozenset[str] = frozenset(
    {
        "context_scaled",
        "uniform_constant",
        "pure_context_orthogonal",
        "closed_loop_boundary_apa_decay",
        "pure_context_orthogonal_v1_25_3",
        "pure_context_orthogonal_v1_25_2",
        "pure_context_orthogonal_v1_25_1",
        "pure_context_orthogonal_v1_25_0",
        "pure_context_orthogonal_v1_24",
    }
)
DEFAULT_POST_BINDING_EFFICACY_MODE = "context_scaled"
UNIFORM_CONSTANT_POST_BINDING_EFFICACY = 0.55
VALID_CLOSE_SITE_INTERACTION_MODES: frozenset[str] = frozenset(
    {"none", "ago2_footprint_steric", "proximate_cooperative", "boltzmann_cooperative", "boltzmann_cooperative_13nt"}
)
VALID_AMPLITUDE_CALIBRATION_MODES: frozenset[str] = frozenset(
    {"raw_biophysical", "nested_cv_calibrated", "rate_space_kinetic_calibrated"}
)
VALID_CDS_SPONGE_OVERLAP_MODES: frozenset[str] = frozenset({"non_overlapping_r07", "additive_legacy", "additive_legacy_v1_24_0"})
DEFAULT_AMPLITUDE_CALIBRATION_MODE = "raw_biophysical"
DEFAULT_CLOSE_SITE_INTERACTION_MODE = "none"
VALID_BACKGROUND_SINK_MODES: frozenset[str] = frozenset(
    {"isolated_per_guide", "shared_competitive_pool"}
)
DEFAULT_BACKGROUND_SINK_MODE = "isolated_per_guide"
VALID_COUNTERFACTUAL_EQUILIBRIUM_MODES: frozenset[str] = frozenset(
    {"fixed_endpoint_activities", "resolved_supply_intervention", "fixed_post_loading_virtual"}
)
DEFAULT_COUNTERFACTUAL_EQUILIBRIUM_MODE = "fixed_endpoint_activities"
VALID_COUPLED_KINETIC_CALIBRATION_MODES: frozenset[str] = frozenset(
    {"baseline_calibrated", "unrepressed_input"}
)
DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE = "baseline_calibrated"
DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY = 0.35
INERT_UNANNOTATED_AGO2_IP_ID = "__unannotated_ago2_ip_mass__"
INERT_OUTSIDE_PANEL_AGO2_IP_ID = "__outside_panel_ago2_ip_mass__"
ISOFORM_BOUND_GUARANTEE_LABELS: dict[str, str] = {
    "exact_unique_configuration": "単一許容構成（不確実性なし）",
    "explicit_transcripts_provided": "明示的3'UTR転写産物比を適用",
    "exact_charnes_cooper_lfp": "線形分数計画による厳密大域境界",
    "exact_calibrated_survival_ratio_lp": "基準量校正・生存率比の線形計画による厳密大域境界",
    "exact_coupled_interval_bnb_1d": "1次元連成平衡・区間分枝限定による厳密境界",
    "exact_coupled_kinetic_krawczyk_bnb_1d": "1次元速度連成Krawczyk区間分枝限定による厳密境界",
    "exact_joint_utr_and_affinity_cartesian": "UTR構成×部位親和性の全許容直積による厳密大域境界",
    "exact_uncoupled_per_gene_affinity_cartesian": "非連成・遺伝子内部位親和性の全直積による厳密大域境界",
    "sampled_joint_utr_and_affinity_range_only": "評価したUTR×親和性構成間の達成範囲（大域包含未保証）",
    "sampled_shared_configurations_range_only": "評価した構成間の範囲（大域境界未保証）",
}
ISOFORM_SHARE_BOUND_GUARANTEE_LABELS: dict[str, str] = {
    "not_applicable_no_utr_sequence": "3'UTR配列未指定",
    "not_applicable_single_or_explicit_utr": "単一3'UTRまたは明示発現比率により確定",
    "exact_explicit_or_single_sequence": "明示比率または単一配列により確定",
    "exact_uncoupled_simplex_vertices": "非連成系シンプレックス頂点による厳密大域境界（一次分数単調性により保証）",
    "coupled_finite_configurations_range_only": "連成系・有限構成評価の範囲（同相・逆相極値および個別走査；大域包含未保証）",
    "coupled_single_gene_simplex_plus_joint_pool_extremes": "連成系・有限構成評価の範囲（個別シンプレックス＋同相・逆相プール極値；大域包含未保証）",
    "conditional_simplex_vertices_plus_joint_pool_extremes": "条件付き頂点＋同相・逆相プール極値による達成範囲（大域包含未保証）",
    "joint_pool_extremes_indirect_range": "未知背景遺伝子による間接連成の有限評価範囲（同相・逆相極値；大域包含未保証）",
    "coupled_single_gene_1d_simplex_grid": "単一未知比率遺伝子の連成シンプレックス走査（評価点範囲）",
    "coupled_per_gene_simplex_plus_joint_extremes_range_only": "遺伝子別連成端点＋全未知遺伝子同時極値での達成範囲（多次元大域保証なし）",
    "decoupled_fixed_guide_plus_joint_pool_extremes_approx": "遊離ガイド固定端点＋全未知遺伝子同時極値による近似範囲（連成個別再計算上限超過・大域未保証）",
}
ISOFORM_SIGN_STATUS_LABELS: dict[str, str] = {
    "sign_flip_excluded": "反転を排除（外側包含区間で同符号を保証）",
    "sign_flip_confirmed": "反転を確認（実在する許容構成間で符号逆転）",
    "unresolved": "未解決（達成構成は同符号だが大域包含未証明）",
}
ISOFORM_CANDIDATE_1_5X_STATUS_LABELS: dict[str, str] = {
    "consistent_included": "全許容構成で1.5倍候補（|log2FC|>=0.585）を保証",
    "consistent_excluded": "全許容構成で1.5倍未満（|log2FC|<0.585）を保証",
    "robustly_included_1_5x": "全許容構成で1.5倍候補（|log2FC|>=0.585）を保証",
    "robustly_excluded_1_5x": "全許容構成で1.5倍未満（|log2FC|<0.585）を保証",
    "threshold_flip_confirmed": "実在する許容構成間で1.5倍採否が逆転",
    "threshold_1_5x_flip_confirmed": "実在する許容構成間で1.5倍採否が逆転",
    "apa_assumption_dependent_1_5x": "未測定3'UTR短縮/APA構成比に依存（遠位部位消失時に1.5倍閾値未満；3'RACE/QuantSeq確認推奨）",
    "affinity_assumption_dependent": "部位親和性の仮定に依存（許容親和性間で1.5倍採否が逆転）",
    "utr_share_assumption_dependent": "3'UTR構成比の仮定に依存（許容比率間で1.5倍採否が逆転）",
    "joint_utr_and_affinity_assumption_dependent": "3'UTR構成比×部位親和性の仮定に依存（1.5倍採否が逆転）",
    "undetermined_unbounded_affinity_space": "未確定（親和性空間の大域包含未証明）",
    "undetermined_joint_utr_affinity_space": "未確定（UTR×親和性同時空間の大域包含未証明）",
    "unresolved": "未解決（達成構成では同一採否だが大域包含未証明）",
}
ISOFORM_BOUND_SCOPE_LABELS: dict[str, str] = {
    "explicit_gene_transcript_profile": "当該遺伝子に明示的転写産物比を指定",
    "exact_marginal_unique": "周辺保持率から一意に決定",
    "unmeasured_distal_apa_interval": "試料固有APA未測定（遠位部位保持率 [0, 1] 感度区間を併記）",
    "exact_marginal_independent_of_other_genes": "大域厳密（他遺伝子の構成に非依存）",
    "conditional_single_gene_other_genes_fixed": "条件付き境界（他遺伝子の構成を基準状態に固定）",
}
VALID_PERTURBATION_STAGES: frozenset[str] = frozenset(
    {"total_mature_mirna", "ago2_loaded_guide", "target_accessible_guide"}
)
VALID_REVERSE_ESTIMAND_MODES: frozenset[str] = frozenset(
    {"donor_population_mean", "treated_biosample_mean"}
)
CONTINUOUS_MATCHING_MODES: frozenset[str] = frozenset(
    {
        "continuous_langmuir",
        "loading_competition_only",
        "target_depletion_only",
        "no_competition",
    }
)
CONTINUOUS_MAX_ACTIVE_FRACTION = 0.92
DEFAULT_APO_AGO2_TURNOVER_RATIO = 1.0
VALID_AGO2_IP_REPLICATE_AGGREGATION_MODES: frozenset[str] = frozenset(
    {"biological_replicates", "technical_pool"}
)
DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE = "biological_replicates"
ANALYSIS_PRESET_PROFILES: dict[str, dict[str, Any]] = {
    "paper_benchmark": dict(V1_25_6_CANONICAL_PRESET),
    "paper_benchmark_v1_25_6": dict(V1_25_6_CANONICAL_PRESET),
    "paper_benchmark_v1_25_5": dict(V1_25_5_CANONICAL_PRESET),
    "paper_benchmark_v1_25_6_lineage_stoich": dict(V1_25_6_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_25_5_lineage_stoich": dict(V1_25_5_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_25_4": dict(V1_25_4_CANONICAL_PRESET),
    "paper_benchmark_v1_25_4_lineage_stoich": dict(V1_25_4_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_25_3": dict(V1_25_3_CANONICAL_PRESET),
    "paper_benchmark_v1_25_3_lineage_stoich": dict(V1_25_3_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_25_2": dict(V1_25_2_CANONICAL_PRESET),
    "paper_benchmark_v1_25_2_lineage_stoich": dict(V1_25_2_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_25_1": dict(V1_25_1_CANONICAL_PRESET),
    "paper_benchmark_v1_25_1_lineage_stoich": dict(V1_25_1_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_25_0": dict(V1_25_0_CANONICAL_PRESET),
    "paper_benchmark_v1_25_0_lineage_stoich": dict(V1_25_0_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_24_1": dict(V1_24_1_CANONICAL_PRESET),
    "paper_benchmark_v1_24_1_lineage_stoich": dict(V1_24_1_LINEAGE_STOICH_PRESET),
    "paper_benchmark_v1_24_0": dict(V1_24_0_CANONICAL_PRESET),
    "paper_benchmark_v1_23_5": dict(V1_23_5_CANONICAL_PRESET),
    "paper_benchmark_v1_23_4": dict(V1_23_4_UNIFIED_SIDECAR_PRESET),
    "paper_benchmark_v1_23": dict(V1_23_CALIBRATED_PRESET),
    "paper_benchmark_v1_22_2": {
        "id": "paper_benchmark_v1_22_2",
        "label": "完全機構参照設定 v1.22.6 (Continuous Langmuir · 統合部位マスク同値 · 連続AGO2ターンオーバー · 正則化前ランク判定FWL · ドナー別nM/4証拠媒介検証)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_22": {
        "id": "paper_benchmark_v1_22",
        "label": "完全機構参照設定 v1.22 (Continuous Langmuir · 純化3′補償分離 · 生理的スポンジ緩衝 · FWL多ファミリー同時推定 · 交互WLS逆推定nM検証)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v2_0": {
        "id": "paper_benchmark_v2_0",
        "label": "完全機構参照設定 v1.22互換別名 (Continuous Langmuir · 統合部位マスク同値 · 連続AGO2ターンオーバー · 正則化前ランク判定FWL)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_20": {
        "id": "paper_benchmark_v1_20",
        "label": "完全機構参照設定 v1.20 (Continuous Langmuir · 3′補償パラログ分離 · 全経路マスク/親和性同期 · 対応ドナーnM/クローン媒介検証)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_19": {
        "id": "paper_benchmark_v1_19",
        "label": "完全機構参照設定 v1.19 (Continuous Langmuir · 連続TF区間外包 · ガイド/ファミリー座標補完 · 局所識別nM・因果媒介検証)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_18": {
        "id": "paper_benchmark_v1_18",
        "label": "完全機構参照設定 v1.18 (Continuous Langmuir · 一次MRE/TF総効果分離 · 6要素部位同一性 · 逆推定nM検証)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_17": {
        "id": "paper_benchmark_v1_17",
        "label": "完全機構参照設定 v1.17 (Continuous Langmuir · UTR×親和性同時符号検証 · 3段階検証濃度域 · 完全再現入力)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_16": {
        "id": "paper_benchmark_v1_16",
        "label": "完全機構モデル基準設定 v1.16 (Continuous Langmuir · 親和性×UTR同時検証 · ドナー×バッチ階数識別 · 検証濃度域分離)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_15": {
        "id": "paper_benchmark_v1_15",
        "label": "完全機構モデル基準設定 v1.15 (Continuous Langmuir · 複数部位独立親和性検証 · 実現シェア保留濃度較正 · 試料設計識別判定)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_14": {
        "id": "paper_benchmark_v1_14",
        "label": "完全機構モデル基準設定 v1.14 (Continuous Langmuir · 独立親和性証拠一意化 · 証人分率事前再生検証 · 4条件媒介・保留用量較正)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_13": {
        "id": "paper_benchmark_v1_13",
        "label": "完全機構モデル基準設定 v1.13 (Continuous Langmuir · 対称実測AGO2-IP・反復内正規化 · 物理部位一意化 · 共通符号証人判定)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_12": {
        "id": "paper_benchmark_v1_12",
        "label": "完全機構モデル基準設定 v1.12 (Continuous Langmuir · 統一AGO2-IP分母 · ガイド別配列照合 · 統一設定解決 · 証人検証境界)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_11": {
        "id": "paper_benchmark_v1_11",
        "label": "完全機構モデル基準設定 v1.11 (Continuous Langmuir · 実効設定恒等性 · 連成Krawczyk境界 · 基準校正速度式)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_10": {
        "id": "paper_benchmark_v1_10",
        "label": "完全機構モデル基準設定 v1.10 (Continuous Langmuir · 装填競合＋標的枯渇 · 区間保証アイソフォーム境界 · 容量整合帰属)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_9": {
        "id": "paper_benchmark_v1_9",
        "label": "完全機構モデル基準設定 v1.9 (Continuous Langmuir · 装填競合＋標的枯渇 · 厳密LFPアイソフォーム境界 · 統一物理帰属)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_8": {
        "id": "paper_benchmark_v1_8",
        "label": "完全機構モデル基準設定 v1.8 (Continuous Langmuir · 装填競合＋標的枯渇 · 反実仮想帰属)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_7": {
        "id": "paper_benchmark_v1_7",
        "label": "論文ベンチマーク設定 v1.7互換 (Continuous Langmuir · 装填競合＋標的枯渇 · 全体比較基準)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "upregulation_top20_loading_only": {
        "id": "upregulation_top20_loading_only",
        "label": "上昇候補Top20抽出向け設定 (Loading Competition Only · 装填競合のみ · 上昇上位抽出向け)",
        "matchingMode": "loading_competition_only",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "direct_repression_depletion_only": {
        "id": "direct_repression_depletion_only",
        "label": "直接抑制順位付け向け設定 (Target Depletion Only · 標的枯渇のみ · 低下順位付け向け)",
        "matchingMode": "target_depletion_only",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_6": {
        "id": "paper_benchmark_v1_6",
        "label": "論文ベンチマーク設定 v1.6互換 (Continuous Langmuir · 稼働AGO2 50% · 12,000:250,000)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_5": {
        "id": "paper_benchmark_v1_5",
        "label": "論文ベンチマーク設定 v1.5互換 (Continuous Langmuir · 稼働AGO2 50% · 12,000:250,000)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "paper_benchmark_v1_4": {
        "id": "paper_benchmark_v1_4",
        "label": "論文ベンチマーク設定 v1.4互換 (Continuous Langmuir · 稼働AGO2 50% · 12,000:250,000)",
        "matchingMode": "continuous_langmuir",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "siteOverlapMode": "competitive",
    },
    "discrete_stable_da": {
        "id": "discrete_stable_da",
        "label": "離散1:1安定マッチング設定 (Stable DA · 稼働AGO2 50% · 12,000:250,000 · 協同的Hill)",
        "matchingMode": "stable_da",
        "maxMirnaMolecules": 12_000,
        "maxMrnaMolecules": 250_000,
        "stoichiometryRatio": 0.048,
        "activeMirnaFraction": 0.5,
        "ago2LoadingMode": "calibrated",
        "ago2PoolMode": "proportional",
        "repressionStrength": 0.8,
        "repressionMode": "cooperative",
        "rankCouplingBeta": 1.5,
    },
}
TOOL_NAME = "MiRAGE:MicroRNA and RNA matching Algorithm for Global transcriptome evaluator"
TPM_TOTAL = 1_000_000.0
DEFAULT_MAX_MIRNA_MOLECULES = 12_000
DEFAULT_MAX_MRNA_MOLECULES = 250_000
DEFAULT_STOICHIOMETRY_RATIO = DEFAULT_MAX_MIRNA_MOLECULES / DEFAULT_MAX_MRNA_MOLECULES
DEFAULT_ACTIVE_MIRNA_FRACTION = 0.5
DEFAULT_REPRESSION_STRENGTH = 0.8
DEFAULT_REPRESSION_MODE = "cooperative"
DEFAULT_REPRESSION_SCALE_S0 = 0.25
DEFAULT_COOPERATIVE_SCALE_S0 = 0.28
DEFAULT_COOPERATIVE_HILL = 1.45
DEFAULT_RANK_COUPLING_BETA = 1.5
DEFAULT_MIN_VIABLE_TPM = 1.0
DEFAULT_AGO2_LOADING_MODE = "calibrated"
DEFAULT_AGO2_POOL_MODE = "proportional"
DEFAULT_AGO2_LOADING_GAMMA = 0.72
DEFAULT_TF_CASCADE_MODE = "auto"

AGO2_5P_NT_AFFINITY: dict[str, float] = {
    "U": 1.00,
    "A": 0.94,
    "C": 0.62,
    "G": 0.58,
}

# Curated census of sequence-specific human Transcription Factors & Transcriptional Co-Regulators (Lambert et al., Cell 2018).
# Post-transcriptional RISC / miRNA-biogenesis / RBP / cell-cycle kinase inhibitors (`AGO2`, `DICER1`, `DROSHA`, `TNRC6A/B`,
# `LIN28A/B`, `IGF2BP1/2/3`, `YTHDF2`, `ELAVL1`, `QKI`, `PTBP1`, `RBFOX2`, `MDM2`, `CDKN1A/B/2A`) are explicitly excluded so
# post-transcriptional cofactors are NEVER mislabeled or propagated as DNA-binding `secondary_tf_cascade` drivers.
POST_TRANSCRIPTIONAL_AND_CELL_CYCLE_COFACTORS: frozenset[str] = frozenset(
    {
        "AGO2", "DICER1", "DROSHA", "TNRC6A", "TNRC6B",
        "LIN28A", "LIN28B", "IGF2BP1", "IGF2BP2", "IGF2BP3", "YTHDF2", "ELAVL1", "QKI", "PTBP1", "RBFOX2",
        "MDM2", "CDKN1A", "CDKN1B", "CDKN2A",
    }
)

HUMAN_TF_REGULATORS: frozenset[str] = frozenset(
    {
        "MYC", "MYCN", "MYCL", "MAX", "MXI1", "HMGA1", "HMGA2",
        "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "TWIST2",
        "E2F1", "E2F2", "E2F3", "E2F4", "E2F5", "E2F6", "E2F7", "E2F8", "RB1", "RBL1", "RBL2",
        "TP53", "TP63", "TP73",
        "STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6",
        "IRF1", "IRF2", "IRF3", "IRF4", "IRF5", "IRF7", "IRF8", "IRF9",
        "FOXO1", "FOXO3", "FOXO4", "FOXM1", "FOXA1", "FOXA2", "FOXA3", "FOXP1", "FOXP2", "FOXP3", "FOXC1", "FOXC2", "FOXK1", "FOXK2",
        "HIF1A", "EPAS1", "ARNT",
        "JUN", "JUNB", "JUND", "FOS", "FOSB", "FOSL1", "FOSL2", "ATF1", "ATF2", "ATF3", "ATF4", "ATF6", "CREB1", "CREBBP", "EP300",
        "SP1", "SP2", "SP3", "SP4", "KLF2", "KLF4", "KLF5", "KLF6", "KLF9", "KLF10", "KLF11", "KLF12", "KLF13", "KLF15", "KLF17",
        "YY1", "CTCF", "REST", "SIN3A", "EZH2", "SUZ12", "EED", "BMI1", "DNMT1", "DNMT3A", "DNMT3B", "TET1", "TET2", "TET3",
        "HDAC1", "HDAC2", "HDAC3", "HDAC4", "HDAC6", "HDAC7", "HDAC9", "SIRT1", "KDM1A", "KDM5B",
        "SMAD1", "SMAD2", "SMAD3", "SMAD4", "SMAD5", "SMAD7",
        "CTNNB1", "TCF7", "TCF7L1", "TCF7L2", "LEF1", "YAP1", "WWTR1", "TEAD1", "TEAD2", "TEAD3", "TEAD4",
        "NFKB1", "NFKB2", "RELA", "RELB", "REL",
        "SOX2", "SOX4", "SOX9", "SOX10", "SOX11", "POU5F1", "NANOG", "SALL4",
        "GATA1", "GATA2", "GATA3", "GATA4", "GATA5", "GATA6", "BCL11A", "BCL11B", "HIC2", "TAL1", "NFE2", "NFE2L2", "BACH1", "BACH2", "MYB", "RUNX1", "RUNX2", "RUNX3",
        "CEBPA", "CEBPB", "CEBPD", "CEBPE", "SPI1", "PAX5", "PAX6", "PAX8", "BCL6", "PRDM1", "MEF2A", "MEF2C", "MEF2D",
        "HNF1A", "HNF1B", "HNF4A", "ONECUT1", "PROX1", "PPARA", "PPARD", "PPARG", "RXRA", "RARA", "RARG", "ESR1", "ESR2", "AR", "NR3C1", "VDR",
        "ETS1", "ETS2", "ETV1", "ETV4", "ETV5", "ERG", "FLI1", "ELK1", "ELK4", "ELF1", "ELF3", "EHF", "GABPA",
        "MITF", "TFEB", "TFE3", "USF1", "USF2", "SREBF1", "SREBF2", "MLX", "MLXIP",
        "NRF1", "TFAM", "XBP1", "DDIT3", "HSF1", "CLOCK", "ARNTL", "BHLHE40", "BHLHE41", "ID1", "ID2", "ID3", "ID4",
        "NOTCH1", "NOTCH2", "NOTCH3", "HES1", "HEY1", "RBPJ", "GLI1", "GLI2", "GLI3",
        "WT1", "EGR1", "EGR2", "EGR3", "ZBTB7A", "ZBTB16", "ZNF148", "ZNF217", "ZNF281", "ZFHX3", "MAF", "MAFB", "MAFG",
        "HOXA9", "HOXA10", "HOXB4", "HOXB7", "HOXC9", "HOXD10", "CDX2", "NKX2-1", "GFI1", "IKZF1", "IKZF3",
        "ARID1A", "ARID3A", "SMARCA4",
    }
)

# Multi-locus human miRNA precursor hairpin genes (miRBase / HGNC chromosomal loci -> mature canonical_name products).
# Single-locus precursors not listed here resolve strictly to their own -5p / -3p arms without merging -1 / -2 / -3 loci.
HUMAN_MULTI_LOCUS_PRECURSORS: dict[str, list[dict[str, Any]]] = {
    "hsa-let-7a": [
        {"locusId": "MIRLET7A1", "cytoband": "9q22.32", "arms": ["hsa-let-7a-5p", "hsa-let-7a-3p"]},
        {"locusId": "MIRLET7A2", "cytoband": "11q24.1", "arms": ["hsa-let-7a-5p", "hsa-let-7a-2-3p"]},
        {"locusId": "MIRLET7A3", "cytoband": "22q13.31", "arms": ["hsa-let-7a-5p", "hsa-let-7a-3p"]},
    ],
    "hsa-let-7f": [
        {"locusId": "MIRLET7F1", "cytoband": "9q22.32", "arms": ["hsa-let-7f-5p", "hsa-let-7f-1-3p"]},
        {"locusId": "MIRLET7F2", "cytoband": "Xp11.22", "arms": ["hsa-let-7f-5p", "hsa-let-7f-2-3p"]},
    ],
    "hsa-miR-1": [
        {"locusId": "MIR1-1", "cytoband": "20q13.33", "arms": ["hsa-miR-1-5p", "hsa-miR-1-3p"]},
        {"locusId": "MIR1-2", "cytoband": "18q11.2", "arms": ["hsa-miR-1-5p", "hsa-miR-1-3p"]},
    ],
    "hsa-miR-7": [
        {"locusId": "MIR7-1", "cytoband": "9q21.32", "arms": ["hsa-miR-7-5p", "hsa-miR-7-1-3p"]},
        {"locusId": "MIR7-2", "cytoband": "15q26.1", "arms": ["hsa-miR-7-5p", "hsa-miR-7-2-3p"]},
        {"locusId": "MIR7-3", "cytoband": "19p13.3", "arms": ["hsa-miR-7-5p"]},
    ],
    "hsa-miR-9": [
        {"locusId": "MIR9-1", "cytoband": "1q22", "arms": ["hsa-miR-9-5p", "hsa-miR-9-3p"]},
        {"locusId": "MIR9-2", "cytoband": "5q14.3", "arms": ["hsa-miR-9-5p", "hsa-miR-9-3p"]},
        {"locusId": "MIR9-3", "cytoband": "15q26.1", "arms": ["hsa-miR-9-5p", "hsa-miR-9-3p"]},
    ],
    "hsa-miR-16": [
        {"locusId": "MIR16-1", "cytoband": "13q14.2", "arms": ["hsa-miR-16-5p", "hsa-miR-16-1-3p"]},
        {"locusId": "MIR16-2", "cytoband": "3q25.33", "arms": ["hsa-miR-16-5p", "hsa-miR-16-2-3p"]},
    ],
    "hsa-miR-19b": [
        {"locusId": "MIR19B1", "cytoband": "13q31.3", "arms": ["hsa-miR-19b-1-5p", "hsa-miR-19b-3p"]},
        {"locusId": "MIR19B2", "cytoband": "Xq26.2", "arms": ["hsa-miR-19b-2-5p", "hsa-miR-19b-3p"]},
    ],
    "hsa-miR-24": [
        {"locusId": "MIR24-1", "cytoband": "9q22.32", "arms": ["hsa-miR-24-1-5p", "hsa-miR-24-3p"]},
        {"locusId": "MIR24-2", "cytoband": "19p13.12", "arms": ["hsa-miR-24-2-5p", "hsa-miR-24-3p"]},
    ],
    "hsa-miR-26a": [
        {"locusId": "MIR26A1", "cytoband": "3p22.2", "arms": ["hsa-miR-26a-5p", "hsa-miR-26a-1-3p"]},
        {"locusId": "MIR26A2", "cytoband": "12q14.1", "arms": ["hsa-miR-26a-5p", "hsa-miR-26a-2-3p"]},
    ],
    "hsa-miR-29b": [
        {"locusId": "MIR29B1", "cytoband": "7q32.3", "arms": ["hsa-miR-29b-1-5p", "hsa-miR-29b-3p"]},
        {"locusId": "MIR29B2", "cytoband": "1q32.2", "arms": ["hsa-miR-29b-2-5p", "hsa-miR-29b-3p"]},
    ],
    "hsa-miR-30c": [
        {"locusId": "MIR30C1", "cytoband": "1p34.2", "arms": ["hsa-miR-30c-5p", "hsa-miR-30c-1-3p"]},
        {"locusId": "MIR30C2", "cytoband": "6q13", "arms": ["hsa-miR-30c-5p", "hsa-miR-30c-2-3p"]},
    ],
    "hsa-miR-92a": [
        {"locusId": "MIR92A1", "cytoband": "13q31.3", "arms": ["hsa-miR-92a-1-5p", "hsa-miR-92a-3p"]},
        {"locusId": "MIR92A2", "cytoband": "Xq26.2", "arms": ["hsa-miR-92a-2-5p", "hsa-miR-92a-3p"]},
    ],
    "hsa-miR-101": [
        {"locusId": "MIR101-1", "cytoband": "1p31.3", "arms": ["hsa-miR-101-5p", "hsa-miR-101-3p.1", "hsa-miR-101-3p.2"]},
        {"locusId": "MIR101-2", "cytoband": "9p24.1", "arms": ["hsa-miR-101-3p.1", "hsa-miR-101-3p.2"]},
    ],
    "hsa-miR-103a": [
        {"locusId": "MIR103A1", "cytoband": "5q34", "arms": ["hsa-miR-103a-3p"]},
        {"locusId": "MIR103A2", "cytoband": "20p13", "arms": ["hsa-miR-103a-2-5p", "hsa-miR-103a-3p"]},
    ],
    "hsa-miR-105": [
        {"locusId": "MIR105-1", "cytoband": "Xq28", "arms": ["hsa-miR-105-5p", "hsa-miR-105-3p"]},
        {"locusId": "MIR105-2", "cytoband": "Xq28", "arms": ["hsa-miR-105-5p", "hsa-miR-105-3p"]},
    ],
    "hsa-miR-124": [
        {"locusId": "MIR124-1", "cytoband": "8p23.1", "arms": ["hsa-miR-124-5p", "hsa-miR-124-3p.1", "hsa-miR-124-3p.2"]},
        {"locusId": "MIR124-2", "cytoband": "8q12.3", "arms": ["hsa-miR-124-5p", "hsa-miR-124-3p.1", "hsa-miR-124-3p.2"]},
        {"locusId": "MIR124-3", "cytoband": "20q13.33", "arms": ["hsa-miR-124-5p", "hsa-miR-124-3p.1", "hsa-miR-124-3p.2"]},
    ],
    "hsa-miR-125b": [
        {"locusId": "MIR125B1", "cytoband": "11q24.1", "arms": ["hsa-miR-125b-5p", "hsa-miR-125b-1-3p"]},
        {"locusId": "MIR125B2", "cytoband": "21q21.1", "arms": ["hsa-miR-125b-5p", "hsa-miR-125b-2-3p"]},
    ],
    "hsa-miR-128": [
        {"locusId": "MIR128-1", "cytoband": "2q21.3", "arms": ["hsa-miR-128-1-5p", "hsa-miR-128-3p"]},
        {"locusId": "MIR128-2", "cytoband": "3p22.3", "arms": ["hsa-miR-128-2-5p", "hsa-miR-128-3p"]},
    ],
    "hsa-miR-129": [
        {"locusId": "MIR129-1", "cytoband": "7q32.1", "arms": ["hsa-miR-129-5p", "hsa-miR-129-1-3p"]},
        {"locusId": "MIR129-2", "cytoband": "11p11.2", "arms": ["hsa-miR-129-5p", "hsa-miR-129-2-3p"]},
    ],
    "hsa-miR-133a": [
        {"locusId": "MIR133A1", "cytoband": "18q11.2", "arms": ["hsa-miR-133a-5p", "hsa-miR-133a-3p"]},
        {"locusId": "MIR133A2", "cytoband": "20q13.33", "arms": ["hsa-miR-133a-5p", "hsa-miR-133a-3p"]},
    ],
    "hsa-miR-135a": [
        {"locusId": "MIR135A1", "cytoband": "3p21.2", "arms": ["hsa-miR-135a-5p", "hsa-miR-135a-3p"]},
        {"locusId": "MIR135A2", "cytoband": "12q23.1", "arms": ["hsa-miR-135a-5p", "hsa-miR-135a-3p"]},
    ],
    "hsa-miR-138": [
        {"locusId": "MIR138-1", "cytoband": "3p21.32", "arms": ["hsa-miR-138-5p", "hsa-miR-138-1-3p"]},
        {"locusId": "MIR138-2", "cytoband": "16q13", "arms": ["hsa-miR-138-5p", "hsa-miR-138-2-3p"]},
    ],
    "hsa-miR-153": [
        {"locusId": "MIR153-1", "cytoband": "2q35", "arms": ["hsa-miR-153-5p", "hsa-miR-153-3p"]},
        {"locusId": "MIR153-2", "cytoband": "7q36.3", "arms": ["hsa-miR-153-5p", "hsa-miR-153-3p"]},
    ],
    "hsa-miR-181a": [
        {"locusId": "MIR181A1", "cytoband": "1q32.1", "arms": ["hsa-miR-181a-5p", "hsa-miR-181a-3p"]},
        {"locusId": "MIR181A2", "cytoband": "9q33.3", "arms": ["hsa-miR-181a-5p", "hsa-miR-181a-2-3p"]},
    ],
    "hsa-miR-181b": [
        {"locusId": "MIR181B1", "cytoband": "1q32.1", "arms": ["hsa-miR-181b-5p", "hsa-miR-181b-3p"]},
        {"locusId": "MIR181B2", "cytoband": "9q33.3", "arms": ["hsa-miR-181b-5p", "hsa-miR-181b-2-3p"]},
    ],
    "hsa-miR-196a": [
        {"locusId": "MIR196A1", "cytoband": "17q21.32", "arms": ["hsa-miR-196a-5p", "hsa-miR-196a-3p"]},
        {"locusId": "MIR196A2", "cytoband": "12q13.13", "arms": ["hsa-miR-196a-5p", "hsa-miR-196a-3p"]},
    ],
    "hsa-miR-199a": [
        {"locusId": "MIR199A1", "cytoband": "19p13.2", "arms": ["hsa-miR-199a-5p", "hsa-miR-199a-3p"]},
        {"locusId": "MIR199A2", "cytoband": "1q24.3", "arms": ["hsa-miR-199a-5p", "hsa-miR-199a-3p"]},
    ],
    "hsa-miR-218": [
        {"locusId": "MIR218-1", "cytoband": "4p15.31", "arms": ["hsa-miR-218-5p", "hsa-miR-218-1-3p"]},
        {"locusId": "MIR218-2", "cytoband": "5q34", "arms": ["hsa-miR-218-5p", "hsa-miR-218-2-3p"]},
    ],
    "hsa-miR-219a": [
        {"locusId": "MIR219A1", "cytoband": "6p21.32", "arms": ["hsa-miR-219a-5p", "hsa-miR-219a-1-3p"]},
        {"locusId": "MIR219A2", "cytoband": "9q34.11", "arms": ["hsa-miR-219a-5p", "hsa-miR-219a-2-3p"]},
    ],
    "hsa-miR-320b": [
        {"locusId": "MIR320B1", "cytoband": "1p13.1", "arms": ["hsa-miR-320b"]},
        {"locusId": "MIR320B2", "cytoband": "1q42.11", "arms": ["hsa-miR-320b"]},
    ],
    "hsa-miR-329": [
        {"locusId": "MIR329-1", "cytoband": "14q32.31", "arms": ["hsa-miR-329-5p", "hsa-miR-329-3p"]},
        {"locusId": "MIR329-2", "cytoband": "14q32.31", "arms": ["hsa-miR-329-5p", "hsa-miR-329-3p"]},
    ],
    "hsa-miR-376a": [
        {"locusId": "MIR376A1", "cytoband": "14q32.31", "arms": ["hsa-miR-376a-5p", "hsa-miR-376a-3p"]},
        {"locusId": "MIR376A2", "cytoband": "14q32.31", "arms": ["hsa-miR-376a-2-5p", "hsa-miR-376a-3p"]},
    ],
    "hsa-miR-450a": [
        {"locusId": "MIR450A1", "cytoband": "Xq26.3", "arms": ["hsa-miR-450a-5p", "hsa-miR-450a-1-3p"]},
        {"locusId": "MIR450A2", "cytoband": "Xq26.3", "arms": ["hsa-miR-450a-5p", "hsa-miR-450a-2-3p"]},
    ],
    "hsa-miR-509": [
        {"locusId": "MIR509-1", "cytoband": "Xq27.3", "arms": ["hsa-miR-509-5p", "hsa-miR-509-3p"]},
        {"locusId": "MIR509-2", "cytoband": "Xq27.3", "arms": ["hsa-miR-509-5p", "hsa-miR-509-3p"]},
        {"locusId": "MIR509-3", "cytoband": "Xq27.3", "arms": ["hsa-miR-509-3-5p", "hsa-miR-509-3p"]},
    ],
    "hsa-miR-514a": [
        {"locusId": "MIR514A1", "cytoband": "Xq27.3", "arms": ["hsa-miR-514a-5p", "hsa-miR-514a-3p"]},
        {"locusId": "MIR514A2", "cytoband": "Xq27.3", "arms": ["hsa-miR-514a-5p", "hsa-miR-514a-3p"]},
        {"locusId": "MIR514A3", "cytoband": "Xq27.3", "arms": ["hsa-miR-514a-5p", "hsa-miR-514a-3p"]},
    ],
    "hsa-miR-550a": [
        {"locusId": "MIR550A1", "cytoband": "7p14.3", "arms": ["hsa-miR-550a-5p", "hsa-miR-550a-3p"]},
        {"locusId": "MIR550A2", "cytoband": "7p14.3", "arms": ["hsa-miR-550a-5p", "hsa-miR-550a-3p"]},
        {"locusId": "MIR550A3", "cytoband": "7p14.3", "arms": ["hsa-miR-550a-3-5p", "hsa-miR-550a-3p"]},
    ],
    "hsa-miR-550b": [
        {"locusId": "MIR550B1", "cytoband": "7p14.3", "arms": ["hsa-miR-550b-3p"]},
        {"locusId": "MIR550B2", "cytoband": "7p14.3", "arms": ["hsa-miR-550b-2-5p", "hsa-miR-550b-3p"]},
    ],
    "hsa-miR-1185": [
        {"locusId": "MIR1185-1", "cytoband": "14q32.31", "arms": ["hsa-miR-1185-5p", "hsa-miR-1185-1-3p"]},
        {"locusId": "MIR1185-2", "cytoband": "14q32.31", "arms": ["hsa-miR-1185-5p", "hsa-miR-1185-2-3p"]},
    ],
    "hsa-miR-1255b": [
        {"locusId": "MIR1255B1", "cytoband": "4q26", "arms": ["hsa-miR-1255b-5p"]},
        {"locusId": "MIR1255B2", "cytoband": "1q24.2", "arms": ["hsa-miR-1255b-5p", "hsa-miR-1255b-2-3p"]},
    ],
    "hsa-miR-3180": [
        {"locusId": "MIR3180-1", "cytoband": "16p13.11", "arms": ["hsa-miR-3180-5p", "hsa-miR-3180-3p"]},
        {"locusId": "MIR3180-2", "cytoband": "16p13.11", "arms": ["hsa-miR-3180-5p", "hsa-miR-3180-3p"]},
        {"locusId": "MIR3180-3", "cytoband": "16p13.11", "arms": ["hsa-miR-3180-5p", "hsa-miR-3180-3p"]},
    ],
    "hsa-miR-4520": [
        {"locusId": "MIR4520-1", "cytoband": "17q23.2", "arms": ["hsa-miR-4520-5p", "hsa-miR-4520-3p"]},
        {"locusId": "MIR4520-2", "cytoband": "17q23.2", "arms": ["hsa-miR-4520-5p", "hsa-miR-4520-2-3p"]},
    ],
}

# Canonical Human Polycistronic Genomic miRNA Clusters (exact chromosomal precursor loci; never cross-chromosome)
GENOMIC_MIRNA_CLUSTERS: dict[str, dict[str, Any]] = {
    "miR-17-92": {
        "label": "miR-17~92 cluster (13q31.3)",
        "stems": ["hsa-miR-17", "hsa-miR-18a", "hsa-miR-19a", "hsa-miR-20a"],
        "loci": ["MIR19B1", "MIR92A1"],
    },
    "miR-106a-363": {
        "label": "miR-106a~363 cluster (Xq26.2)",
        "stems": ["hsa-miR-106a", "hsa-miR-18b", "hsa-miR-20b", "hsa-miR-363"],
        "loci": ["MIR19B2", "MIR92A2"],
    },
    "miR-106b-25": {
        "label": "miR-106b~25 cluster (7q22.1)",
        "stems": ["hsa-miR-106b", "hsa-miR-93", "hsa-miR-25"],
        "loci": [],
    },
    "miR-23a-27a-24-2": {
        "label": "miR-23a~27a~24-2 cluster (19p13.12)",
        "stems": ["hsa-miR-23a", "hsa-miR-27a"],
        "loci": ["MIR24-2"],
    },
    "miR-23b-27b-24-1": {
        "label": "miR-23b~27b~24-1 cluster (9q22.32)",
        "stems": ["hsa-miR-23b", "hsa-miR-27b"],
        "loci": ["MIR24-1"],
    },
    "miR-200b-200a-429": {
        "label": "miR-200b~200a~429 cluster (1p36.33)",
        "stems": ["hsa-miR-200b", "hsa-miR-200a", "hsa-miR-429"],
        "loci": [],
    },
    "miR-200c-141": {
        "label": "miR-200c~141 cluster (12p13.31)",
        "stems": ["hsa-miR-200c", "hsa-miR-141"],
        "loci": [],
    },
    "miR-100-let7a2-125b1": {
        "label": "miR-100~let-7a-2~125b-1 cluster (11q24.1)",
        "stems": ["hsa-miR-100"],
        "loci": ["MIRLET7A2", "MIR125B1"],
    },
    "miR-99a-let7c-125b2": {
        "label": "miR-99a~let-7c~125b-2 cluster (21q21.1)",
        "stems": ["hsa-miR-99a", "hsa-let-7c"],
        "loci": ["MIR125B2"],
    },
    "miR-15a-16-1": {
        "label": "miR-15a~16-1 cluster (13q14.2)",
        "stems": ["hsa-miR-15a"],
        "loci": ["MIR16-1"],
    },
    "miR-15b-16-2": {
        "label": "miR-15b~16-2 cluster (3q25.33)",
        "stems": ["hsa-miR-15b"],
        "loci": ["MIR16-2"],
    },
    "miR-183-96-182": {
        "label": "miR-183~96~182 cluster (7q32.2)",
        "stems": ["hsa-miR-183", "hsa-miR-96", "hsa-miR-182"],
        "loci": [],
    },
    "miR-143-145": {
        "label": "miR-143~145 cluster (5q32)",
        "stems": ["hsa-miR-143", "hsa-miR-145"],
        "loci": [],
    },
    "miR-221-222": {
        "label": "miR-221~222 cluster (Xp11.3)",
        "stems": ["hsa-miR-221", "hsa-miR-222"],
        "loci": [],
    },
}

PERTURBATION_PRESETS: dict[str, dict[str, Any]] = {
    "up_10x": {
        "code": "up_10x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 10.0,
        "occupancy": None,
        "direction": "up",
        "default_eta": 0.0,
        "label": "上昇 ×10 (総成熟miRNA量×10 → 同一装填較正)",
    },
    "up_100x": {
        "code": "up_100x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 100.0,
        "occupancy": None,
        "direction": "up",
        "default_eta": 0.0,
        "label": "上昇 ×100 (総成熟miRNA量×100 → 同一装填較正)",
    },
    "up_1000x": {
        "code": "up_1000x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 1000.0,
        "occupancy": None,
        "direction": "up",
        "default_eta": 0.0,
        "label": "上昇 ×1000 (総成熟miRNA量×1000 → 同一装填較正)",
    },
    "mimic_5pct": {
        "code": "mimic_5pct",
        "mode": "mimic_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.05,
        "direction": "up",
        "default_eta": 0.0,
        "label": "外因性Mimic AGO2装填重みシェア 5% (極低用量)",
    },
    "mimic_10pct": {
        "code": "mimic_10pct",
        "mode": "mimic_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.10,
        "direction": "up",
        "default_eta": 0.0,
        "label": "外因性Mimic AGO2装填重みシェア 10% (低用量)",
    },
    "mimic_15pct": {
        "code": "mimic_15pct",
        "mode": "mimic_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.15,
        "direction": "up",
        "default_eta": 0.0,
        "label": "外因性Mimic AGO2装填重みシェア 15% (中低用量)",
    },
    "mimic_25pct": {
        "code": "mimic_25pct",
        "mode": "mimic_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.25,
        "direction": "up",
        "default_eta": 0.0,
        "label": "外因性Mimic AGO2装填重みシェア 25% (中用量)",
    },
    "mimic_35pct": {
        "code": "mimic_35pct",
        "mode": "mimic_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.35,
        "direction": "up",
        "default_eta": 0.0,
        "label": "外因性Mimic AGO2装填重みシェア 35% (標準急性条件)",
    },
    "mimic_50pct": {
        "code": "mimic_50pct",
        "mode": "mimic_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.50,
        "direction": "up",
        "default_eta": 0.0,
        "label": "外因性Mimic AGO2装填重みシェア 50% (高負荷・Ago2競合大)",
    },
    "lentiviral_oe": {
        "code": "lentiviral_oe",
        "mode": "lentiviral_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.12,
        "direction": "up",
        "default_eta": 0.18,
        "label": "Lentiviral / Pol III 安定発現 (装填重みシェア 12% + 2次TF伝播)",
    },
    "crispr_ko": {
        "code": "crispr_ko",
        "mode": "crispr_ko",
        "stage": "total_mature_mirna",
        "multiplier": 0.0,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "単一遺伝子座 CRISPR KO (当該ローカス両鎖欠失・重複ローカス按分・2次TF伝播)",
    },
    "crispr_all_loci_ko": {
        "code": "crispr_all_loci_ko",
        "mode": "crispr_all_loci_ko",
        "stage": "total_mature_mirna",
        "multiplier": 0.0,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "重複全遺伝子座 一括CRISPR KO (全コードローカス同時欠失 + 2次TF伝播)",
    },
    "lna_antagomir": {
        "code": "lna_antagomir",
        "mode": "family_accessible_fold",
        "stage": "target_accessible_guide",
        "multiplier": 0.02,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.12,
        "label": "LNA-ASO 立体阻害 (AGO2装填維持・標的結合98%阻害 / Hogan 2014)",
    },
    "tough_decoy": {
        "code": "tough_decoy",
        "mode": "family_accessible_fold",
        "stage": "target_accessible_guide",
        "multiplier": 0.05,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "Tough Decoy / Sponge結合競合阻害 (AGO2装填維持・標的結合95%阻害 + 2次TF伝播)",
    },
    "antagomir_degradation": {
        "code": "antagomir_degradation",
        "mode": "family_loaded_fold",
        "stage": "ago2_loaded_guide",
        "multiplier": 0.02,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.12,
        "label": "分解誘導型 Antagomir / TDMD阻害 (装填ガイド98%分解・AGO2枠解放)",
    },
    "cluster_ko": {
        "code": "cluster_ko",
        "mode": "cluster_fold",
        "stage": "total_mature_mirna",
        "multiplier": 0.0,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "ポリシストロニック・クラスター一括 CRISPR KO (+ 2次TF伝播)",
    },
    "cluster_oe": {
        "code": "cluster_oe",
        "mode": "cluster_occupancy",
        "stage": "ago2_loaded_guide",
        "multiplier": None,
        "occupancy": 0.20,
        "direction": "up",
        "default_eta": 0.18,
        "label": "ポリシストロニック・クラスター共発現 (計20%重みシェア + 2次TF伝播)",
    },
    "down_0_1x": {
        "code": "down_0_1x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 0.1,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.0,
        "label": "低下 ×1/10 (総成熟miRNA量×0.1 → 同一装填較正)",
    },
    "down_0_01x": {
        "code": "down_0_01x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 0.01,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "低下 ×1/100 (総成熟miRNA量×0.01 → 同一装填較正)",
    },
    "down_0_001x": {
        "code": "down_0_001x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 0.001,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "低下 ×1/1000 (総成熟miRNA量×0.001 → 同一装填較正)",
    },
    "down_ko": {
        "code": "down_ko",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 0.0,
        "occupancy": None,
        "direction": "down",
        "default_eta": 0.28,
        "label": "低下 ×0 [KO]",
    },
    "no_change": {
        "code": "no_change",
        "mode": "no_change",
        "stage": "total_mature_mirna",
        "multiplier": 1.0,
        "occupancy": None,
        "direction": "unchanged",
        "default_eta": 0.0,
        "label": "無摂動対照 (×1.0 恒等検証)",
    },
    # Backward-compatible aliases:
    "weak": {
        "code": "up_100x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 100.0,
        "occupancy": None,
        "direction": "up",
        "default_eta": 0.0,
        "label": "上昇 ×100 (総成熟miRNA量×100 → 同一装填較正)",
    },
    "strong": {
        "code": "up_1000x",
        "mode": "fold",
        "stage": "total_mature_mirna",
        "multiplier": 1000.0,
        "occupancy": None,
        "direction": "up",
        "default_eta": 0.0,
        "label": "上昇 ×1000 (総成熟miRNA量×1000 → 同一装填較正)",
    },
}

@dataclass(frozen=True)
class MirnaInputRow:
    raw_name: str
    canonical_name: str
    value: float

@dataclass(frozen=True)
class MirnaInputParseResult:
    rows: list[MirnaInputRow]
    warnings: list[str]
    input_format: str
    source_label: str

@dataclass(frozen=True)
class TargetCandidate:
    gene_symbol: str
    targetscan_family: str
    context_score: float | None
    context_score_percentile: float | None
    weighted_context_score: float | None
    weighted_context_score_percentile: float | None
    prediction_rank: int
    site_count: int = 1
    representative_transcript_id: str = ""
    site_type_summary: str = ""
    utr_span: str = ""
    mean_isoform_ratio: float = 1.0

def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()

def name_key(value: str) -> str:
    value = value.strip().lower()
    value = value.replace("_", "-")
    value = re.sub(r"\s+", "", value)
    return value

from mirage_core.mirna_token_resolver import (
    is_sequencing_qc_artifact_token,
    query_catalog_and_major_guides,
    register_alias_map_metadata,
    resolve_human_mirna_token,
)

_ALIAS_MAP_CACHE: dict[tuple[str, int, int], dict[str, tuple[str, ...]]] = {}
_ALIAS_MAP_LOCK = threading.Lock()

def read_alias_map(conn: sqlite3.Connection) -> dict[str, tuple[str, ...]]:
    cache_tok: tuple[str, int, int] | None = None
    if conn.total_changes == 0 and not conn.in_transaction:
        try:
            for _seq, nm, fp in conn.execute("PRAGMA database_list").fetchall():
                if nm == "main" and fp:
                    st = Path(str(fp)).stat()
                    cache_tok = (str(Path(str(fp)).resolve()), int(st.st_mtime_ns), int(st.st_size))
                    break
        except OSError:
            cache_tok = None
    if cache_tok is not None:
        with _ALIAS_MAP_LOCK:
            hit = _ALIAS_MAP_CACHE.get(cache_tok)
        if hit is not None:
            return hit

    grouped: dict[str, set[str]] = {}
    for row in conn.execute("SELECT alias_key, canonical_name FROM mirna_name_map"):
        grouped.setdefault(str(row[0]), set()).add(str(row[1]))
    cat_table = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'mirna_catalog'"
    ).fetchone()
    if cat_table:
        for row in conn.execute("SELECT canonical_name FROM mirna_catalog"):
            cn_val = str(row[0] or "").strip()
            if cn_val:
                ck_val = name_key(cn_val)
                if ck_val not in grouped:
                    grouped[ck_val] = {cn_val}
    legacy_table = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'mirna_legacy_name_map'"
    ).fetchone()
    if legacy_table:
        for row in conn.execute("SELECT alias_key, canonical_name FROM mirna_legacy_name_map"):
            grouped.setdefault(str(row[0]), set()).add(str(row[1]))
    res_map = {key: tuple(sorted(values)) for key, values in grouped.items()}
    cat_s, maj_s, bare_arms = query_catalog_and_major_guides(conn)
    register_alias_map_metadata(res_map, cat_s, maj_s, bare_arms)
    if cache_tok is not None:
        with _ALIAS_MAP_LOCK:
            if len(_ALIAS_MAP_CACHE) >= 16:
                _ALIAS_MAP_CACHE.pop(next(iter(_ALIAS_MAP_CACHE)), None)
            _ALIAS_MAP_CACHE[cache_tok] = res_map
    return res_map

def normalize_mirna_names(
    raw_name: str,
    alias_map: dict[str, tuple[str, ...] | str],
    *,
    conn: sqlite3.Connection | None = None,
    table_raw_lower: set[str] | None = None,
) -> tuple[list[str], bool]:
    return resolve_human_mirna_token(raw_name, alias_map, conn=conn, table_raw_lower=table_raw_lower)

def parse_signed_float(value: Any) -> float | None:
    if value is None:
        return None
    text = str(value).strip().replace(",", "")
    if not text:
        return None
    try:
        parsed = float(text)
    except ValueError:
        return None
    if not math.isfinite(parsed):
        return None
    return parsed

def parse_float(value: Any) -> float | None:
    parsed = parse_signed_float(value)
    if parsed is None or parsed < 0:
        return None
    return parsed

def sniff_dialect(text: str) -> csv.Dialect:
    sample = text[:4096]
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;")
    except csv.Error:
        dialect = csv.excel_tab if "\t" in sample else csv.excel
        return dialect

def looks_like_header(row: list[str]) -> bool:
    normalized = {cell.strip().lower() for cell in row}
    if normalized & NAME_HEADERS:
        return True
    if normalized & VALUE_HEADERS:
        return True
    return len(row) >= 2 and parse_float(row[1]) is None

def parse_mirna_table(
    text: str,
    alias_map: dict[str, tuple[str, ...]],
    *,
    value_column: str | None = None,
) -> tuple[list[MirnaInputRow], list[str]]:
    warnings: list[str] = []
    text = text.strip("\ufeff \n\r\t")
    if not text:
        raise ValueError("miRNA expression input is empty.")

    reader = csv.reader(io.StringIO(text), dialect=sniff_dialect(text))
    rows = [row for row in reader if any(cell.strip() for cell in row)]
    if not rows:
        raise ValueError("miRNA expression input has no readable rows.")
    if len(rows) > MAX_MIRNA_INPUT_ROWS:
        raise ValueError(f"miRNA expression input has too many rows; maximum is {MAX_MIRNA_INPUT_ROWS}.")

    header: list[str] | None = None
    header_raw: list[str] | None = None
    data_rows = rows
    name_idx = 0
    value_indices: list[int] = [1]

    if looks_like_header(rows[0]):
        header_raw = [cell.strip() for cell in rows[0]]
        header = [c.lower() for c in header_raw]
        data_rows = rows[1:]
        for i, item in enumerate(header):
            if item in NAME_HEADERS:
                name_idx = i
                break
        if value_column and value_column.strip():
            target_vc = value_column.strip().lower()
            matched_vc = [i for i, item in enumerate(header) if i != name_idx and item == target_vc]
            if len(matched_vc) != 1:
                raise ValueError(
                    f"Specified mirnaValueColumn '{value_column}' was not uniquely found in header {header_raw}."
                )
            value_indices = [matched_vc[0]]
        else:
            matched_vh = [i for i, item in enumerate(header) if i != name_idx and item in VALUE_HEADERS]
            if matched_vh:
                value_indices = [matched_vh[0]]
            else:
                other_cols = [i for i in range(len(header)) if i != name_idx]
                if len(other_cols) >= 2 and data_rows and all(
                    len(r) > max(other_cols) and all(parse_float(r[ci]) is not None for ci in other_cols)
                    for r in data_rows[: min(16, len(data_rows))]
                ):
                    value_indices = other_cols
                elif other_cols:
                    value_indices = [other_cols[0]]

    table_raw_lower = {
        name_key(r[name_idx])
        for r in data_rows
        if len(r) > name_idx and r[name_idx].strip()
    }

    if len(value_indices) >= 2:
        # Multi-replicate biological library table (e.g. GSE310325 3-replicate AQ-seq):
        # normalize each replicate library to closed composition first, then scale by mean library depth!
        valid_entries: list[tuple[str, list[str], list[float]]] = []
        col_totals = [0.0] * len(value_indices)
        for row_num, row in enumerate(data_rows, start=2 if header else 1):
            if len(row) <= max([name_idx, *value_indices]):
                warnings.append(f"Row {row_num} was skipped because it has fewer than {len(value_indices) + 1} columns.")
                continue
            raw_name = row[name_idx].strip()
            vals = [parse_float(row[ci]) for ci in value_indices]
            if not raw_name or any(v is None for v in vals):
                warnings.append(f"Row {row_num} was skipped because miRNA name or expression value is invalid.")
                continue
            if is_sequencing_qc_artifact_token(raw_name):
                warnings.append(f"{raw_name} was excluded as a sequencing QC/spike-in artifact and was skipped.")
                continue
            canonicals, matched = normalize_mirna_names(raw_name, alias_map, table_raw_lower=table_raw_lower)
            if not matched:
                warnings.append(
                    f"{raw_name} was not found in the human miRBase/TargetScan name map and was skipped."
                )
                continue
            if len(canonicals) > 1:
                warnings.append(
                    f"{raw_name} maps to {len(canonicals)} miRBase IDs; expression was split equally."
                )
            fvals = [float(v) for v in vals if v is not None]
            for k_i, fv in enumerate(fvals):
                col_totals[k_i] += fv
            valid_entries.append((raw_name, canonicals, fvals))
        pos_col_indices = [k_i for k_i, tot in enumerate(col_totals) if tot > 0.0]
        if not valid_entries or not pos_col_indices:
            raise ValueError("No valid miRNA expression rows were found.")
        mean_depth = math.fsum(col_totals[k_i] for k_i in pos_col_indices) / float(len(pos_col_indices))
        parsed_multi: list[MirnaInputRow] = []
        for raw_name, canonicals, fvals in valid_entries:
            mean_share = math.fsum(fvals[k_i] / col_totals[k_i] for k_i in pos_col_indices) / float(len(pos_col_indices))
            pooled_val = mean_depth * mean_share
            if pooled_val <= 0.0:
                continue
            per_can = pooled_val / float(len(canonicals))
            parsed_multi.extend(
                MirnaInputRow(raw_name=raw_name, canonical_name=canonical, value=per_can)
                for canonical in canonicals
            )
        if not parsed_multi:
            raise ValueError("No valid miRNA expression rows were found.")
        warnings.append(
            f"Pooled {len(pos_col_indices)} replicate columns with equal library-composition weight."
        )
        return parsed_multi, warnings

    value_idx = value_indices[0]
    parsed: list[MirnaInputRow] = []
    for row_num, row in enumerate(data_rows, start=2 if header else 1):
        if len(row) <= max(name_idx, value_idx):
            warnings.append(f"Row {row_num} was skipped because it has fewer than two columns.")
            continue
        raw_name = row[name_idx].strip()
        value = parse_float(row[value_idx])
        if not raw_name or value is None:
            warnings.append(f"Row {row_num} was skipped because miRNA name or expression value is invalid.")
            continue
        if is_sequencing_qc_artifact_token(raw_name):
            warnings.append(f"{raw_name} was excluded as a sequencing QC/spike-in artifact and was skipped.")
            continue
        canonicals, matched = normalize_mirna_names(raw_name, alias_map, table_raw_lower=table_raw_lower)
        if not matched:
            warnings.append(
                f"{raw_name} was not found in the human miRBase/TargetScan name map and was skipped."
            )
            continue
        if len(canonicals) > 1:
            warnings.append(
                f"{raw_name} maps to {len(canonicals)} miRBase IDs; expression was split equally."
            )
        share = value / len(canonicals)
        parsed.extend(
            MirnaInputRow(raw_name=raw_name, canonical_name=canonical, value=share)
            for canonical in canonicals
        )

    if not parsed:
        raise ValueError("No valid miRNA expression rows were found.")
    return parsed, warnings

def normalize_read_sequence(sequence: str) -> str:
    return re.sub(r"[^ACGTN]", "", sequence.strip().upper().replace("U", "T"))

def mirna_sequence_index(conn: sqlite3.Connection) -> tuple[dict[str, list[str]], list[int]]:
    rows = conn.execute(
        """
        SELECT DISTINCT canonical_name, sequence
        FROM mirna_sequence_map
        WHERE sequence IS NOT NULL AND sequence <> ''
          AND canonical_name GLOB 'hsa-*'
        ORDER BY canonical_name, sequence
        """
    ).fetchall()
    exact: dict[str, list[str]] = {}
    for row in rows:
        sequence = normalize_read_sequence(row["sequence"])
        if len(sequence) < MIN_SEQUENCE_MATCH_LENGTH:
            continue
        exact.setdefault(sequence, []).append(row["canonical_name"])
    lengths = sorted({len(sequence) for sequence in exact}, reverse=True)
    if not exact:
        raise ValueError("miRBase-compatible mature miRNA sequences are not loaded in the reference database.")
    return exact, lengths

def assign_read_to_mirnas(
    sequence: str,
    sequence_index: tuple[dict[str, list[str]], list[int]],
) -> list[str]:
    clean = normalize_read_sequence(sequence)
    if len(clean) < MIN_SEQUENCE_MATCH_LENGTH:
        return []
    exact, lengths = sequence_index
    for length in lengths:
        if len(clean) < length:
            continue
        prefix = clean[:length]
        if "N" in prefix:
            continue
        names = exact.get(prefix)
        if names:
            return names
    return []

def add_sequence_count(
    counts: dict[str, float],
    sequence: str,
    value: float,
    sequence_index: tuple[dict[str, list[str]], list[int]],
    stats: Counter,
    assignment_cache: dict[str, tuple[str, ...]] | None = None,
) -> None:
    stats["reads_seen"] += value
    names: list[str] | tuple[str, ...]
    cached = assignment_cache.get(sequence) if assignment_cache is not None else None
    if cached is not None:
        names = cached
        stats["assignment_cache_hits"] += 1
    else:
        names = assign_read_to_mirnas(sequence, sequence_index)
        if assignment_cache is not None:
            if len(assignment_cache) >= MAX_SEQUENCE_ASSIGNMENT_CACHE:
                assignment_cache.clear()
            assignment_cache[sequence] = tuple(names)
    if not names:
        stats["unmapped_reads"] += value
        return
    stats["mapped_reads"] += value
    if len(names) > 1:
        stats["ambiguous_reads"] += value
    share = value / len(names)
    for name in names:
        counts[name] = counts.get(name, 0.0) + share

def fasta_count_from_header(header: str) -> float:
    token = header.strip().split()[0]
    match = re.match(r"^\d+-(\d+)$", token)
    if match:
        return float(match.group(1))
    match = re.search(r"(?:count=|reads=|_x|[-_:])(\d+)$", token, flags=re.IGNORECASE)
    if match and not re.match(r"^[A-Za-z]{1,4}\d+$", token):
        return float(match.group(1))
    return 1.0

def parse_fasta_handle(
    handle: io.TextIOBase,
    sequence_index: tuple[dict[str, list[str]], list[int]],
) -> tuple[dict[str, float], Counter]:
    counts: dict[str, float] = {}
    stats: Counter = Counter()
    assignment_cache: dict[str, tuple[str, ...]] = {}
    header = ""
    sequence_parts: list[str] = []

    def flush_record() -> None:
        if not header or not sequence_parts:
            return
        add_sequence_count(
            counts,
            "".join(sequence_parts),
            fasta_count_from_header(header),
            sequence_index,
            stats,
            assignment_cache,
        )

    while True:
        raw_line = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        if not raw_line:
            break
        if len(raw_line) > MAX_SEQUENCE_LINE_CHARS:
            raise ValueError("FASTA input contains an excessively long line.")
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush_record()
            header = line[1:]
            sequence_parts = []
        else:
            sequence_parts.append(line)
    flush_record()
    return counts, stats

def parse_fastq_handle(
    handle: io.TextIOBase,
    sequence_index: tuple[dict[str, list[str]], list[int]],
) -> tuple[dict[str, float], Counter]:
    counts: dict[str, float] = {}
    stats: Counter = Counter()
    assignment_cache: dict[str, tuple[str, ...]] = {}
    while True:
        header = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        if not header:
            break
        sequence = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        plus = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        quality = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        if any(len(line) > MAX_SEQUENCE_LINE_CHARS for line in (header, sequence, plus, quality)):
            raise ValueError("FASTQ input contains an excessively long line.")
        if not sequence or not plus or not quality:
            stats["malformed_records"] += 1
            break
        if not header.startswith("@") or not plus.startswith("+"):
            stats["malformed_records"] += 1
            continue
        add_sequence_count(counts, sequence.strip(), 1.0, sequence_index, stats, assignment_cache)
        if stats["reads_seen"] and int(stats["reads_seen"]) % 5_000_000 == 0:
            print(f"  scanned {int(stats['reads_seen'])} FASTQ reads", flush=True)
    return counts, stats

def merge_sequence_counts(target: dict[str, float], source: dict[str, float]) -> None:
    for name, value in source.items():
        target[name] = target.get(name, 0.0) + value

def summarize_sequence_parse(
    counts: dict[str, float],
    stats: Counter,
    source_label: str,
    input_format: str,
) -> MirnaInputParseResult:
    if not counts:
        raise ValueError(f"No reads in {source_label} matched miRBase-compatible mature miRNA sequences.")
    warnings = [
        (
            f"{input_format} conversion: mapped {stats['mapped_reads']:.0f} of "
            f"{stats['reads_seen']:.0f} read molecules to {len(counts)} miRBase miRNAs."
        )
    ]
    if stats["unmapped_reads"]:
        warnings.append(
            f"{stats['unmapped_reads']:.0f} read molecules were not assigned to miRBase-compatible mature miRNAs."
        )
    if stats["ambiguous_reads"]:
        warnings.append(
            f"{stats['ambiguous_reads']:.0f} read molecules matched sequences assigned to multiple miRBase IDs; counts were split equally."
        )
    if stats["malformed_records"]:
        warnings.append(f"{stats['malformed_records']:.0f} malformed FASTQ records were skipped.")
    rows = [
        MirnaInputRow(raw_name=name, canonical_name=name, value=value)
        for name, value in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
        if value > 0
    ]
    return MirnaInputParseResult(rows=rows, warnings=warnings, input_format=input_format, source_label=source_label)

def open_sequence_text_path(path: Path) -> io.TextIOBase:
    if path.suffix.lower() == ".gz":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")

def detect_text_input_format(text: str, file_name: str = "") -> str:
    suffixes = "".join(Path(file_name).suffixes).lower()
    if suffixes.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return "fastq"
    if suffixes.endswith((".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz")):
        return "fasta"
    stripped = text.lstrip("\ufeff \n\r\t")
    if stripped.startswith(">"):
        return "fasta"
    lines = [line for line in stripped.splitlines()[:4]]
    if len(lines) >= 4 and lines[0].startswith("@") and lines[2].startswith("+"):
        return "fastq"
    return "table"

def parse_sequence_text(
    conn: sqlite3.Connection,
    text: str,
    file_name: str,
    input_format: str,
) -> MirnaInputParseResult:
    sequence_index = mirna_sequence_index(conn)
    handle = io.StringIO(text)
    if input_format == "fasta":
        counts, stats = parse_fasta_handle(handle, sequence_index)
    elif input_format == "fastq":
        counts, stats = parse_fastq_handle(handle, sequence_index)
    else:
        raise ValueError(f"Unsupported sequence input format: {input_format}")
    return summarize_sequence_parse(counts, stats, file_name or "pasted sequence input", input_format.upper())

def parse_sequence_path(conn: sqlite3.Connection, path: Path) -> MirnaInputParseResult:
    suffixes = "".join(path.suffixes).lower()
    if suffixes.endswith(".zip"):
        return parse_reads_zip_path(conn, path)
    input_format = detect_text_input_format("", path.name)
    if input_format not in {"fasta", "fastq"}:
        raise ValueError(f"Unsupported server file extension for miRNA reads: {path.name}")
    sequence_index = mirna_sequence_index(conn)
    with open_sequence_text_path(path) as handle:
        if input_format == "fasta":
            counts, stats = parse_fasta_handle(handle, sequence_index)
        else:
            counts, stats = parse_fastq_handle(handle, sequence_index)
    return summarize_sequence_parse(counts, stats, str(path), input_format.upper())

def archive_member_format(name: str) -> str | None:
    suffixes = "".join(Path(name).suffixes).lower()
    if suffixes.endswith((".fastq", ".fq")):
        return "fastq"
    if suffixes.endswith((".fa", ".fasta", ".fna", ".txt")):
        return "fasta"
    return None

def parse_reads_zip_archive(
    conn: sqlite3.Connection,
    archive: ZipFile,
    source_label: str,
    max_uncompressed_bytes: int = MAX_ARCHIVE_UNCOMPRESSED_BYTES,
) -> MirnaInputParseResult:
    sequence_index = mirna_sequence_index(conn)
    combined_counts: dict[str, float] = {}
    combined_stats: Counter = Counter()
    fasta_members = 0
    fastq_members = 0
    members = [info for info in archive.infolist() if not info.is_dir()]
    if len(members) > MAX_ARCHIVE_MEMBERS:
        raise ValueError(f"ZIP archive has too many members; maximum is {MAX_ARCHIVE_MEMBERS}.")
    declared_size = sum(info.file_size for info in members)
    if declared_size > max_uncompressed_bytes:
        raise ValueError("ZIP archive expands beyond the configured safety limit.")

    for info in members:
        input_format = archive_member_format(info.filename)
        if input_format is None:
            continue
        if info.flag_bits & 0x1:
            raise ValueError("Encrypted ZIP members are not supported.")
        if input_format == "fasta":
            fasta_members += 1
        else:
            fastq_members += 1
        with archive.open(info, "r") as raw:
            text_handle = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
            if input_format == "fasta":
                counts, stats = parse_fasta_handle(text_handle, sequence_index)
            else:
                counts, stats = parse_fastq_handle(text_handle, sequence_index)
        merge_sequence_counts(combined_counts, counts)
        combined_stats.update(stats)

    if fasta_members + fastq_members == 0:
        raise ValueError(f"No FASTA or FASTQ files were found inside {source_label}.")
    result = summarize_sequence_parse(combined_counts, combined_stats, source_label, "Reads ZIP")
    result.warnings.insert(
        0,
        f"ZIP conversion: streamed {fasta_members} FASTA and {fastq_members} FASTQ files from {source_label}.",
    )
    return result

def parse_reads_zip_path(conn: sqlite3.Connection, path: Path) -> MirnaInputParseResult:
    try:
        with ZipFile(path) as archive:
            return parse_reads_zip_archive(conn, archive, str(path))
    except BadZipFile as exc:
        raise ValueError(f"Invalid ZIP archive: {path.name}") from exc

def parse_reads_zip_bytes(conn: sqlite3.Connection, raw_bytes: bytes, file_name: str) -> MirnaInputParseResult:
    try:
        with ZipFile(io.BytesIO(raw_bytes)) as archive:
            return parse_reads_zip_archive(conn, archive, file_name, MAX_INLINE_DECOMPRESSED_BYTES)
    except BadZipFile as exc:
        raise ValueError(f"Invalid ZIP archive: {file_name}") from exc

def gzip_decompress_limited(raw_bytes: bytes) -> bytes:
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb") as handle:
        data = handle.read(MAX_INLINE_DECOMPRESSED_BYTES + 1)
    if len(data) > MAX_INLINE_DECOMPRESSED_BYTES:
        raise ValueError("Compressed inline input expands beyond the safety limit; use file upload streaming.")
    return data

def parse_mirna_path(
    conn: sqlite3.Connection,
    path: Path,
    source_label: str | None = None,
    *,
    value_column: str | None = None,
) -> MirnaInputParseResult:
    label = source_label or str(path)
    suffixes = "".join(path.suffixes).lower()
    if suffixes.endswith(".zip"):
        result = parse_reads_zip_path(conn, path)
        return MirnaInputParseResult(result.rows, result.warnings, result.input_format, label)

    input_format = detect_text_input_format("", path.name)
    if input_format in {"fasta", "fastq"}:
        try:
            result = parse_sequence_path(conn, path)
        except (gzip.BadGzipFile, EOFError) as exc:
            raise ValueError(f"Invalid or truncated gzip input: {label}") from exc
        return MirnaInputParseResult(result.rows, result.warnings, result.input_format, label)

    alias_map = read_alias_map(conn)
    with open_sequence_text_path(path) as handle:
        text = handle.read(MAX_INLINE_DECOMPRESSED_BYTES + 1)
    if len(text.encode("utf-8", errors="ignore")) > MAX_INLINE_DECOMPRESSED_BYTES:
        raise ValueError("Expression table expands beyond the configured safety limit.")
    rows, warnings = parse_mirna_table(text, alias_map, value_column=value_column)
    return MirnaInputParseResult(rows=rows, warnings=warnings, input_format="table", source_label=label)

def server_file_path_from_payload(payload: dict[str, Any]) -> Path | None:
    raw_path = str(payload.get("serverFilePath") or "").strip()
    if not raw_path:
        return None
    if os.environ.get("MIRAGE_ALLOW_SERVER_PATH") != "1":
        raise ValueError("Server-side file paths are disabled. Set MIRAGE_ALLOW_SERVER_PATH=1 for trusted local use.")
    root_text = os.environ.get("MIRAGE_INPUT_ROOTS") or str(Path.cwd())
    roots = [Path(item).expanduser().resolve() for item in root_text.split(os.pathsep) if item.strip()]
    target = Path(raw_path).expanduser().resolve()
    if not target.exists() or not target.is_file():
        raise ValueError("Server-side input file was not found.")
    if not any(target == root or root in target.parents for root in roots):
        raise ValueError("Server-side input file is outside MIRAGE_INPUT_ROOTS.")
    return target

def parse_mirna_payload(
    conn: sqlite3.Connection,
    payload: dict[str, Any],
    transient_input_path: Path | None = None,
    transient_source_label: str | None = None,
) -> MirnaInputParseResult:
    alias_map = read_alias_map(conn)
    opts_in = payload.get("options") if isinstance(payload.get("options"), dict) else {}
    val_col = str(payload.get("mirnaValueColumn") or opts_in.get("mirnaValueColumn") or "").strip() or None
    if transient_input_path is not None:
        return parse_mirna_path(conn, transient_input_path, transient_source_label, value_column=val_col)

    raw_mir_dict = payload.get("customMirnaCounts")
    if isinstance(raw_mir_dict, dict) and raw_mir_dict:
        from mirage_core.mirna_token_resolver import is_sequencing_qc_artifact_token, resolve_human_mirna_token

        rows_d: list[MirnaInputRow] = []
        warns_d: list[str] = []
        unmapped_d = 0
        for raw_k, raw_v in raw_mir_dict.items():
            tok_s = str(raw_k or "").strip()
            if not tok_s or is_sequencing_qc_artifact_token(tok_s):
                continue
            fv = float(raw_v)
            if fv < 0.0:
                raise ValueError(f"Negative miRNA abundance ({fv}) for {tok_s!r}.")
            if fv == 0.0:
                continue
            cans, ok_tok = resolve_human_mirna_token(tok_s, alias_map, conn=conn)
            if ok_tok and cans:
                split_v = fv / float(len(cans))
                for c_nm in cans:
                    rows_d.append(MirnaInputRow(raw_name=tok_s, canonical_name=c_nm, value=split_v))
            else:
                unmapped_d += 1
        if unmapped_d > 0:
            warns_d.append(f"{unmapped_d} miRNA rows could not be mapped to canonical human mature miRNAs and were skipped.")
        if not rows_d:
            raise ValueError("No valid positive human miRNA entries were found in customMirnaCounts.")
        return MirnaInputParseResult(rows=rows_d, warnings=warns_d, input_format="dict", source_label="in_memory_dict")

    demo_input = str(payload.get("demoInput") or "").strip()
    if demo_input:
        demo_path = DEMO_INPUTS.get(demo_input)
        if demo_path is None:
            raise ValueError("Unknown demo input.")
        if not demo_path.exists():
            raise ValueError("Demo FASTQ input was not found on the server.")
        return parse_mirna_path(conn, demo_path, demo_input, value_column=val_col)

    server_path = server_file_path_from_payload(payload)
    if server_path:
        return parse_mirna_path(conn, server_path, value_column=val_col)

    file_name = str(payload.get("fileName") or "").strip()
    if payload.get("fileContentBase64"):
        try:
            raw_bytes = base64.b64decode(str(payload["fileContentBase64"]), validate=True)
        except ValueError as exc:
            raise ValueError("fileContentBase64 is not valid base64.") from exc
        suffixes = "".join(Path(file_name).suffixes).lower()
        if suffixes.endswith(".zip"):
            return parse_reads_zip_bytes(conn, raw_bytes, file_name or "uploaded.zip")
        if suffixes.endswith(".gz"):
            try:
                raw_text = gzip_decompress_limited(raw_bytes).decode("utf-8", errors="replace")
            except (gzip.BadGzipFile, EOFError) as exc:
                raise ValueError("Uploaded gzip input is invalid or truncated.") from exc
        else:
            raw_text = raw_bytes.decode("utf-8", errors="replace")
        detected = detect_text_input_format(raw_text, file_name)
        if detected in {"fasta", "fastq"}:
            return parse_sequence_text(conn, raw_text, file_name, detected)
        rows, warnings = parse_mirna_table(raw_text, alias_map, value_column=val_col)
        return MirnaInputParseResult(rows=rows, warnings=warnings, input_format="table", source_label=file_name)

    file_text = str(payload.get("fileText") or payload.get("pastedText") or "")
    detected = detect_text_input_format(file_text, file_name)
    if detected in {"fasta", "fastq"}:
        return parse_sequence_text(conn, file_text, file_name, detected)
    rows, warnings = parse_mirna_table(file_text, alias_map, value_column=val_col)
    return MirnaInputParseResult(rows=rows, warnings=warnings, input_format="table", source_label=file_name or "text input")

def validate_job_id(job_id: str) -> str:
    if not JOB_ID_RE.fullmatch(job_id):
        raise ValueError("Invalid jobId.")
    return job_id

def is_safe_result_filename(filename: str) -> bool:
    return bool(RESULT_FILENAME_RE.fullmatch(filename)) and ".." not in filename

def csv_safe_value(value: Any) -> Any:
    if not isinstance(value, str):
        return value
    if value.startswith(CSV_FORMULA_PREFIXES):
        return f"'{value}"
    return value

def csv_safe_row(row: dict[str, Any]) -> dict[str, Any]:
    return {key: csv_safe_value(value) for key, value in row.items()}

def largest_remainder_counts(
    weights: dict[str, float],
    total_molecules: int,
    *,
    min_positive: bool = False,
) -> dict[str, int]:
    positive = {name: float(weights[name]) for name in sorted(weights) if float(weights[name]) > 0}
    if not positive or total_molecules <= 0:
        return {}

    weight_sum = math.fsum(positive.values())
    minimum = 1 if min_positive and total_molecules >= len(positive) else 0
    distributable = total_molecules - (minimum * len(positive))
    exact = {name: value / weight_sum * distributable for name, value in positive.items()}
    counts = {name: minimum + int(math.floor(amount)) for name, amount in exact.items()}

    delta = total_molecules - sum(counts.values())
    remainders = sorted(
        positive,
        key=lambda name: (exact[name] - math.floor(exact[name]), positive[name], name),
        reverse=True,
    )
    if delta > 0:
        for name in remainders[:delta]:
            counts[name] += 1
    if sum(counts.values()) != total_molecules:
        raise ValueError("Virtual molecule allocation did not preserve the requested total.")
    return {name: count for name, count in counts.items() if count > 0}

def ranked_molecule_stream(counts: dict[str, int], seed: int) -> list[str]:
    """Order virtual molecules 1-by-1 with coordinate-wise hash tie-breaking invariant to input row/dict order."""
    ordered_names = sorted(name for name, count in counts.items() if count > 0)
    tie_break = {
        name: stable_seed("tie_break_v2", seed, name) / float(1 << 48)
        for name in ordered_names
    }
    heap: list[tuple[int, int, float, str, int]] = []
    for name in ordered_names:
        count = int(counts[name])
        heapq.heappush(heap, (-count, -count, tie_break[name], name, count))

    ranked: list[str] = []
    while heap:
        neg_remaining, neg_total, tie, name, total = heapq.heappop(heap)
        remaining = -neg_remaining
        ranked.append(name)
        remaining -= 1
        if remaining > 0:
            heapq.heappush(heap, (-remaining, neg_total, tie, name, total))
    return ranked

def stable_seed(*parts: Any) -> int:
    digest = hashlib.sha256("|".join(str(part) for part in parts).encode("utf-8")).hexdigest()
    return int(digest[:12], 16)

def parse_fraction(value: Any, default: float = DEFAULT_ACTIVE_MIRNA_FRACTION) -> float:
    if value is None or value == "":
        return default
    parsed = float(value)
    if parsed > 1:
        parsed = parsed / 100.0
    if not 0 < parsed <= 1:
        raise ValueError("activeMirnaFraction must be > 0 and <= 1.")
    return parsed

def parse_repression_strength(value: Any, default: float = DEFAULT_REPRESSION_STRENGTH) -> float:
    if value is None or value == "":
        return default
    parsed = float(value)
    if parsed >= 1.0:
        parsed = parsed / 100.0
    if not math.isfinite(parsed) or not (0.01 <= parsed <= 0.99):
        raise ValueError("repressionStrength must be between 0.01 (1%) and 0.99 (99%).")
    return parsed

def parse_perturbation_preset(effect: Any) -> dict[str, Any]:
    key = str(effect or "").strip()
    preset = PERTURBATION_PRESETS.get(key)
    if preset is None:
        allowed = ", ".join(
            code for code in PERTURBATION_PRESETS if code not in {"weak", "strong"}
        )
        raise ValueError(f"Unsupported perturbation preset '{key}'. Choose one of: {allowed}.")
    return preset

def parse_bool_flag(value: Any, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "on"}:
        return True
    if text in {"0", "false", "no", "off", ""}:
        return False
    raise ValueError(f"Invalid boolean flag: {value}")

def parse_rank_coupling_beta(value: Any, default: float = DEFAULT_RANK_COUPLING_BETA) -> float:
    if value is None or value == "":
        return default
    parsed = float(value)
    if not math.isfinite(parsed) or not (0.0 <= parsed <= 10.0):
        raise ValueError("rankCouplingBeta must be between 0.0 and 10.0.")
    return parsed

def parse_repression_mode(value: Any, default: str = DEFAULT_REPRESSION_MODE) -> str:
    if value is None or str(value).strip() == "":
        return default
    mode = str(value).strip().lower()
    if mode not in {"cooperative", "variable", "fixed"}:
        raise ValueError("repressionMode must be 'cooperative', 'variable', or 'fixed'.")
    return mode

def parse_ago2_loading_mode(value: Any, default: str = DEFAULT_AGO2_LOADING_MODE) -> str:
    if value is None or str(value).strip() == "":
        return default
    mode = str(value).strip().lower()
    if mode not in {"calibrated", "calibrated_strict", "5nt_linear", "linear"}:
        raise ValueError("ago2LoadingMode must be 'calibrated', 'calibrated_strict', '5nt_linear', or 'linear'.")
    return mode

def parse_ago2_pool_mode(value: Any, default: str = DEFAULT_AGO2_POOL_MODE) -> str:
    if value is None or str(value).strip() == "":
        return default
    mode = str(value).strip().lower()
    if mode not in {"proportional", "ranked_cutoff"}:
        raise ValueError("ago2PoolMode must be 'proportional' or 'ranked_cutoff'.")
    return mode

def parse_stoichiometry_ratio(value: Any, default: float | None = None) -> float | None:
    if value is None or str(value).strip() == "":
        return default
    parsed = float(value)
    if not math.isfinite(parsed) or not (0.001 <= parsed <= 10.0):
        raise ValueError("stoichiometryRatio (miRNA:mRNA molecule ratio) must be between 0.001 and 10.0.")
    return parsed

def parse_tf_cascade_eta(value: Any, preset_default_eta: float = 0.0) -> tuple[str, float]:
    if value is None or str(value).strip() == "" or str(value).strip().lower() == "auto":
        return "auto", max(0.0, min(1.0, float(preset_default_eta)))
    raw = str(value).strip().lower()
    if raw in {"off", "none", "0", "false"}:
        return "off", 0.0
    if raw == "acute":
        return "acute", 0.04
    if raw == "subacute":
        return "subacute", 0.12
    if raw in {"chronic", "on", "true"}:
        return "chronic", 0.28
    parsed = float(value)
    if not math.isfinite(parsed) or not (0.0 <= parsed <= 1.0):
        raise ValueError("tfCascadeMode/eta must be 'auto', 'chronic', 'subacute', 'off', or a float in [0.0, 1.0].")
    return "custom", parsed

def calibrate_mirna_weights_for_ago2(
    conn: sqlite3.Connection,
    mirna_weights: dict[str, float],
    mode: str = DEFAULT_AGO2_LOADING_MODE,
    gamma_load: float = DEFAULT_AGO2_LOADING_GAMMA,
    *,
    sequence_overrides: dict[str, str] | None = None,
) -> dict[str, float]:
    """Convert raw small RNA-seq counts into effective Ago2-RISC loading weights (5'-nt MID affinity × saturable loading).

    Pure coordinate-wise transformation: depends solely on each miRNA's own raw abundance and 5'-nucleotide,
    never on the count of positive species, guaranteeing strict Control-Perturbation weight invariance.
    """
    parsed_mode = parse_ago2_loading_mode(mode)
    positive_keys = [k for k, v in mirna_weights.items() if float(v) > 0]
    if parsed_mode == "linear" or not positive_keys:
        return {k: max(0.0, float(v)) for k, v in mirna_weights.items()}

    placeholders = ",".join("?" for _ in positive_keys)
    seq_rows = conn.execute(
        f"SELECT canonical_name, sequence FROM mirna_catalog WHERE canonical_name IN ({placeholders})",
        positive_keys,
    ).fetchall()
    nt_affinity_map: dict[str, float] = {}
    for row in seq_rows:
        name = str(row[0])
        seq = str(row[1] or "").strip().upper().replace("T", "U")
        nt5 = seq[:1] if seq else "U"
        nt_affinity_map[name] = AGO2_5P_NT_AFFINITY.get(nt5, 0.85)
    if sequence_overrides:
        for ov_name, ov_seq in sequence_overrides.items():
            s_ov = str(ov_seq or "").strip().upper().replace("T", "U")
            if s_ov:
                nt_affinity_map[str(ov_name)] = AGO2_5P_NT_AFFINITY.get(s_ov[:1], 0.85)

    eff_exp = 1.0 if parsed_mode == "5nt_linear" else gamma_load
    calibrated: dict[str, float] = {}
    for name, val in mirna_weights.items():
        fval = float(val)
        if fval <= 0.0:
            calibrated[name] = 0.0
        else:
            lam = nt_affinity_map.get(name, 0.85)
            calibrated[name] = (lam * fval) if eff_exp == 1.0 else (lam * math.pow(fval, eff_exp))
    return calibrated

def build_exogenous_pool_share_weights(
    base_weights: dict[str, float],
    perturbed_members: list[str],
    canonical: str,
    specified_share: float,
) -> tuple[dict[str, float], bool]:
    """Add exogenous miRNA weight ΔW = W_endo * p / (1 - p) so perturbed species hold exact pool weight share p.

    Shared identically by single-run Mimic/Lentiviral/Cluster perturbation and the 5-point Dose-Response sweep
    without any hidden target-count rescaling.
    """
    if not (0.0 < specified_share < 1.0):
        raise ValueError("Specified exogenous pool weight share must be strictly between 0 and 1.")
    variant_weights = {str(k): max(0.0, float(v)) for k, v in base_weights.items()}
    total_endogenous = sum(val for val in variant_weights.values() if val > 0)
    ref_pool = total_endogenous if total_endogenous > 0 else 1.0
    delta_mimic = ref_pool * (specified_share / (1.0 - specified_share))
    assigned_to_canonical_fallback = False
    if len(perturbed_members) > 1:
        fam_base_sum = sum(max(0.0, variant_weights.get(m, 0.0)) for m in perturbed_members)
        if fam_base_sum > 0:
            for member in perturbed_members:
                share = max(0.0, variant_weights.get(member, 0.0)) / fam_base_sum
                variant_weights[member] = max(0.0, variant_weights.get(member, 0.0)) + delta_mimic * share
        else:
            variant_weights[canonical] = max(0.0, variant_weights.get(canonical, 0.0)) + delta_mimic
            assigned_to_canonical_fallback = True
    else:
        variant_weights[canonical] = max(0.0, variant_weights.get(canonical, 0.0)) + delta_mimic
    return variant_weights, assigned_to_canonical_fallback

def effective_match_repression(
    candidate: TargetCandidate,
    repression_strength: float,
    repression_mode: str = DEFAULT_REPRESSION_MODE,
    s0: float = DEFAULT_REPRESSION_SCALE_S0,
) -> float:
    """Compute per-match mRNA repression efficiency α_{m,g} (fixed, exponential variable, or multi-site cooperative Hill)."""
    if repression_mode == "fixed" or s0 <= 0:
        return repression_strength
    raw_w = (
        candidate.weighted_context_score
        if candidate.weighted_context_score is not None
        else (candidate.context_score or 0.0)
    )
    affinity = max(0.0, -float(raw_w))
    if affinity <= 0.0:
        return 0.02 * repression_strength
    if repression_mode == "cooperative":
        sites = max(1, int(candidate.site_count or 1))
        kappa_site = 1.0 + 0.22 * min(3, sites - 1)
        x = math.pow(affinity * kappa_site, DEFAULT_COOPERATIVE_HILL)
        x0 = math.pow(DEFAULT_COOPERATIVE_SCALE_S0, DEFAULT_COOPERATIVE_HILL)
        eff = repression_strength * (x / (x + x0))
        return max(0.015 * repression_strength, min(repression_strength, eff))
    eff = repression_strength * (1.0 - math.pow(2.0, -affinity / s0))
    return max(0.02 * repression_strength, min(repression_strength, eff))

def normalize_gene_symbol(raw_gene: str) -> str:
    gene = raw_gene.strip()
    if not gene:
        return ""
    if gene.startswith("ENSG") and "_" in gene:
        suffix = gene.split("_", 1)[1].strip()
        if suffix:
            return suffix
    return gene

AUX_METADATA_HEADERS = {
    "transcript_id",
    "transcript",
    "ensembl_gene_id",
    "ensembl_transcript_id",
    "biotype",
    "gene_biotype",
    "description",
    "chr",
    "chrom",
    "chromosome",
    "start",
    "end",
    "strand",
}

_HEADERLESS_COL_RE = re.compile(r"^(?:col_)?(\d+)$", re.IGNORECASE)

def _parse_headerless_col_index(
    spec: str,
    num_cols: int,
    role: str,
    source_label: str,
) -> int:
    raw = spec.strip()
    matched = _HEADERLESS_COL_RE.match(raw)
    if not matched:
        raise ValueError(
            f"Headerless RNA-seq table ({source_label}) has no column names; "
            f"specify {role} as 'col_1'..'col_{num_cols}' (got '{spec}')."
        )
    col_num = int(matched.group(1))
    if col_num < 1 or col_num > num_cols:
        raise ValueError(
            f"Specified {role} '{spec}' is out of range for headerless table ({source_label}) "
            f"with {num_cols} columns (valid: col_1..col_{num_cols})."
        )
    return col_num - 1

def _resolve_rna_columns_and_unit(
    header_raw: list[str] | None,
    num_cols: int,
    source_label: str,
    *,
    gene_column: str | None = None,
    value_column: str | None = None,
    length_column: str | None = None,
    input_unit: str = "auto",
) -> tuple[int, int, int | None, str, str, dict[str, Any]]:
    """Deterministically resolve (gene_idx, val_idx, length_idx, unit, formula, provenance) invariant to column order."""
    req_unit = (input_unit or "auto").strip().lower()
    if req_unit not in {"auto", "tpm", "fpkm", "rpkm", "counts", "cpm"}:
        raise ValueError("inputUnit must be 'auto', 'tpm', 'fpkm', 'rpkm', 'counts', or 'cpm'.")

    if header_raw is None:
        if num_cols < 2:
            raise ValueError(f"RNA-seq table ({source_label}) requires at least 2 columns (Gene_Symbol, Value).")
        gene_idx = (
            _parse_headerless_col_index(gene_column, num_cols, "geneColumn", source_label)
            if gene_column and gene_column.strip()
            else 0
        )
        detected_unit = (
            "counts"
            if req_unit == "counts"
            else ("cpm" if req_unit == "cpm" else (req_unit if req_unit != "auto" else "tpm"))
        )
        if value_column and value_column.strip():
            val_idx = _parse_headerless_col_index(value_column, num_cols, "valueColumn", source_label)
            if val_idx == gene_idx:
                raise ValueError(
                    f"Specified valueColumn '{value_column}' collides with geneColumn 'col_{gene_idx + 1}' in {source_label}."
                )
        else:
            if num_cols > 2 and not (detected_unit == "counts" and num_cols == 3 and gene_idx == 0):
                raise ValueError(
                    f"Headerless multi-column RNA-seq table ({source_label}) is ambiguous ({num_cols} columns). "
                    "Add column headers or specify valueColumn (e.g. 'col_2' or 'col_3')."
                )
            non_gene_cols = [i for i in range(num_cols) if i != gene_idx]
            val_idx = non_gene_cols[0]

        length_idx: int | None = None
        if length_column and length_column.strip():
            length_idx = _parse_headerless_col_index(length_column, num_cols, "lengthColumn", source_label)
            if length_idx in {gene_idx, val_idx}:
                raise ValueError(
                    f"Specified lengthColumn '{length_column}' collides with gene/value column in {source_label}."
                )
        elif detected_unit == "counts":
            rem_cols = [i for i in range(num_cols) if i not in {gene_idx, val_idx}]
            if len(rem_cols) == 1:
                length_idx = rem_cols[0]
            else:
                raise ValueError(
                    f"Raw counts in {source_label} require an effective_length/length column "
                    "(specify lengthColumn explicitly when >3 headerless columns are present)."
                )

        if detected_unit == "counts" and length_idx is None:
            raise ValueError(
                f"Raw counts in {source_label} require an effective_length/length column to compute molar TPM."
            )
        formula = (
            "counts_over_length_kb_to_tpm_1e6"
            if detected_unit == "counts"
            else ("cpm_uncorrected_scaled_to_1e6" if detected_unit == "cpm" else f"{detected_unit}_scaled_to_tpm_1e6")
        )
        prov = {
            "hasHeader": False,
            "selectedGeneColumn": f"col_{gene_idx + 1}",
            "selectedValueColumn": f"col_{val_idx + 1}",
            "selectedLengthColumn": f"col_{length_idx + 1}" if length_idx is not None else None,
            "requestedInputUnit": req_unit,
            "detectedInputUnit": detected_unit,
            "conversionFormula": formula,
            "candidateValueColumns": [
                f"col_{i + 1}" for i in range(num_cols) if i != gene_idx and i != length_idx
            ],
        }
        return gene_idx, val_idx, length_idx, detected_unit, formula, prov

    header_clean = [c.strip() for c in header_raw]
    header_norm = [c.lower() for c in header_clean]

    # 1. Canonical gene column resolution (priority-ordered, independent of column position!)
    gene_idx = 0
    if gene_column and gene_column.strip():
        target_g = gene_column.strip().lower()
        matches_g = [i for i, h in enumerate(header_norm) if h == target_g]
        if len(matches_g) != 1:
            raise ValueError(f"Specified geneColumn '{gene_column}' was not uniquely found in {header_clean}.")
        gene_idx = matches_g[0]
    else:
        found_g = False
        for prio_g in RNA_GENE_HEADERS_PRIORITY:
            matches_g = [i for i, h in enumerate(header_norm) if h == prio_g]
            if len(matches_g) == 1:
                gene_idx = matches_g[0]
                found_g = True
                break
        if not found_g:
            matches_any_g = [i for i, h in enumerate(header_norm) if h in RNA_GENE_HEADERS]
            gene_idx = matches_any_g[0] if matches_any_g else 0

    # 2. Candidate value & length columns
    len_idxs = [i for i, h in enumerate(header_norm) if i != gene_idx and h in LENGTH_HEADERS]
    non_aux_idxs = [
        i
        for i, h in enumerate(header_norm)
        if i != gene_idx and h not in LENGTH_HEADERS and h not in AUX_METADATA_HEADERS
    ]
    candidate_col_names = sorted({header_clean[i] for i in non_aux_idxs}, key=lambda s: s.lower())

    val_idx: int | None = None
    if value_column and value_column.strip():
        target_v = value_column.strip().lower()
        matches_v = [i for i, h in enumerate(header_norm) if i != gene_idx and h == target_v]
        if len(matches_v) != 1:
            raise ValueError(
                f"Specified valueColumn '{value_column}' was not uniquely found in {source_label} (available: {header_clean})."
            )
        val_idx = matches_v[0]
    else:
        tpm_idxs = [i for i in non_aux_idxs if header_norm[i] == "tpm"]
        fpkm_idxs = [i for i in non_aux_idxs if header_norm[i] == "fpkm"]
        rpkm_idxs = [i for i in non_aux_idxs if header_norm[i] == "rpkm"]
        raw_idxs = [i for i in non_aux_idxs if header_norm[i] in RAW_COUNT_HEADERS]
        cpm_idxs = [i for i in non_aux_idxs if header_norm[i] in CPM_HEADERS]
        gen_idxs = [i for i in non_aux_idxs if header_norm[i] in GENERIC_MOLAR_HEADERS]
        unknown_idxs = [
            i
            for i in non_aux_idxs
            if header_norm[i] not in ({"tpm"} | LENGTH_NORM_HEADERS | RAW_COUNT_HEADERS | CPM_HEADERS | GENERIC_MOLAR_HEADERS)
        ]

        if req_unit == "tpm":
            pool = tpm_idxs or (gen_idxs if not unknown_idxs else []) or (non_aux_idxs if len(non_aux_idxs) == 1 and not raw_idxs else [])
            if len(pool) != 1:
                raise ValueError(f"Ambiguous or missing TPM column in {source_label} (candidates: {candidate_col_names}); specify valueColumn.")
            val_idx = pool[0]
        elif req_unit in {"fpkm", "rpkm"}:
            pool = [i for i in non_aux_idxs if header_norm[i] == req_unit] or (fpkm_idxs + rpkm_idxs)
            if len(pool) != 1:
                raise ValueError(f"Ambiguous or missing {req_unit.upper()} column in {source_label} (candidates: {candidate_col_names}); specify valueColumn.")
            val_idx = pool[0]
        elif req_unit == "counts":
            pool = raw_idxs or (non_aux_idxs if len(non_aux_idxs) == 1 else [])
            if len(pool) != 1:
                raise ValueError(f"Ambiguous or missing raw count column in {source_label} (candidates: {candidate_col_names}); specify valueColumn.")
            val_idx = pool[0]
        elif req_unit == "cpm":
            pool = cpm_idxs or raw_idxs or (non_aux_idxs if len(non_aux_idxs) == 1 else [])
            if len(pool) != 1:
                raise ValueError(f"Ambiguous or missing CPM column in {source_label} (candidates: {candidate_col_names}); specify valueColumn.")
            val_idx = pool[0]
        else:
            # Auto mode: strictly deterministic unit hierarchy (TPM > FPKM > RPKM), rejecting unresolvable multi-column tables!
            if len(tpm_idxs) > 1 or len(fpkm_idxs) > 1 or len(rpkm_idxs) > 1 or len(raw_idxs) > 1 or len(cpm_idxs) > 1:
                raise ValueError(
                    f"Multiple value columns of the same unit were found in {source_label} ({candidate_col_names}); specify valueColumn explicitly."
                )
            if unknown_idxs and len(non_aux_idxs) > 1:
                raise ValueError(
                    f"Multiple candidate columns found in {source_label} ({candidate_col_names}); specify valueColumn and inputUnit explicitly."
                )
            if len(tpm_idxs) == 1:
                val_idx = tpm_idxs[0]
            elif len(fpkm_idxs) == 1:
                val_idx = fpkm_idxs[0]
            elif len(rpkm_idxs) == 1:
                val_idx = rpkm_idxs[0]
            elif len(non_aux_idxs) == 1:
                val_idx = non_aux_idxs[0]
            else:
                raise ValueError(
                    f"Ambiguous value columns in {source_label} ({candidate_col_names}); specify valueColumn and inputUnit explicitly."
                )

    col_norm = header_norm[val_idx]
    if req_unit != "auto":
        detected_unit = req_unit
    elif col_norm == "tpm":
        detected_unit = "tpm"
    elif col_norm in LENGTH_NORM_HEADERS:
        detected_unit = col_norm
    elif col_norm in RAW_COUNT_HEADERS or "count" in col_norm:
        detected_unit = "counts"
    elif col_norm in CPM_HEADERS:
        raise ValueError(
            f"Column '{header_clean[val_idx]}' in {source_label} is CPM/RPM (not gene-length corrected TPM). "
            "Provide TPM/FPKM, counts + effective_length, or explicitly set inputUnit='cpm'."
        )
    else:
        detected_unit = "tpm"

    length_idx: int | None = None
    if detected_unit == "counts":
        if length_column and length_column.strip():
            target_l = length_column.strip().lower()
            matches_l = [i for i, h in enumerate(header_norm) if i not in {gene_idx, val_idx} and h == target_l]
            if len(matches_l) != 1:
                raise ValueError(f"Specified lengthColumn '{length_column}' was not uniquely found in {header_clean}.")
            length_idx = matches_l[0]
        else:
            # Prefer effective_length over nominal length when both exist (e.g. Salmon quant.sf)
            eff_matches = [i for i in len_idxs if i != val_idx and ("effective" in header_norm[i] or "eff" in header_norm[i])]
            if len(eff_matches) == 1:
                length_idx = eff_matches[0]
            elif len(len_idxs) == 1 and len_idxs[0] != val_idx:
                length_idx = len_idxs[0]
            elif len(len_idxs) > 1:
                length_idx = sorted(len_idxs, key=lambda idx_l: (0 if "effective" in header_norm[idx_l] else 1, header_norm[idx_l]))[0]
        if length_idx is None:
            raise ValueError(
                f"Raw count column '{header_clean[val_idx]}' in {source_label} cannot be converted to molar TPM without "
                "effective transcript/gene length. Add an 'effective_length'/'length' column, upload TPM/FPKM, or set inputUnit='cpm'."
            )

    if detected_unit == "counts":
        formula = "rpk_from_counts_over_length_kb_scaled_to_tpm_1e6"
    elif detected_unit in {"fpkm", "rpkm"}:
        formula = f"{detected_unit}_exact_molar_rescaling_to_tpm_1e6"
    elif detected_unit == "cpm":
        formula = "cpm_non_length_corrected_scaled_to_1e6"
    else:
        formula = "molar_tpm_scaled_to_1e6"

    prov = {
        "hasHeader": True,
        "selectedGeneColumn": header_clean[gene_idx],
        "selectedValueColumn": header_clean[val_idx],
        "selectedLengthColumn": header_clean[length_idx] if length_idx is not None else None,
        "requestedInputUnit": req_unit,
        "detectedInputUnit": detected_unit,
        "conversionFormula": formula,
        "candidateValueColumns": candidate_col_names,
    }
    return gene_idx, val_idx, length_idx, detected_unit, formula, prov

def _parse_rna_table_core(
    text: str,
    source_label: str = "custom RNA-seq",
    *,
    gene_column: str | None = None,
    value_column: str | None = None,
    length_column: str | None = None,
    input_unit: str = "auto",
) -> tuple[dict[str, float], list[str], list[str], dict[str, Any]]:
    """Parse an RNA-seq table with deterministic column/unit provenance and length-corrected count->TPM support."""
    warnings: list[str] = []
    text = text.strip("\ufeff \n\r\t")
    if not text:
        raise ValueError("RNA-seq input is empty.")

    reader = csv.reader(io.StringIO(text), dialect=sniff_dialect(text))
    rows = [row for row in reader if any(cell.strip() for cell in row) and not row[0].lstrip().startswith("#")]
    if not rows:
        raise ValueError("RNA-seq input has no readable rows.")
    if len(rows) > MAX_RNA_INPUT_ROWS:
        raise ValueError(f"RNA-seq input exceeds {MAX_RNA_INPUT_ROWS} rows.")

    first_norm = {cell.strip().lower() for cell in rows[0]}
    has_header = (
        bool(first_norm & RNA_GENE_HEADERS)
        or bool(first_norm & VALUE_HEADERS)
        or bool(first_norm & LENGTH_HEADERS)
        or (len(rows[0]) >= 2 and parse_signed_float(rows[0][1]) is None)
    )
    header_raw = rows[0] if has_header else None
    data_rows = rows[1:] if has_header else rows

    gene_idx, val_idx, length_idx, detected_unit, _formula, provenance = _resolve_rna_columns_and_unit(
        header_raw,
        len(rows[0]),
        source_label,
        gene_column=gene_column,
        value_column=value_column,
        length_column=length_column,
        input_unit=input_unit,
    )
    if len(provenance.get("candidateValueColumns") or []) > 1 and not value_column:
        warnings.append(
            f"RNA-seq ({source_label}): multiple numeric columns detected ({provenance['candidateValueColumns']}); "
            f"selected '{provenance['selectedValueColumn']}' ({detected_unit.upper()}) by molar unit priority. "
            "Specify valueColumn explicitly to select a different column."
        )
    if detected_unit == "cpm":
        warnings.append(
            f"RNA-seq ({source_label}): inputUnit='cpm' lacks transcript-length normalization; molar target capacity is approximated without gene-length correction."
        )

    max_needed_idx = max([gene_idx, val_idx] + ([length_idx] if length_idx is not None else []))
    aggregated_nonneg: dict[str, float] = {}
    skipped = 0
    for row in data_rows:
        if len(row) <= max_needed_idx:
            skipped += 1
            continue
        gene = normalize_gene_symbol(row[gene_idx])
        val = parse_signed_float(row[val_idx])
        if not gene or val is None:
            skipped += 1
            continue
        if val < 0:
            raise ValueError(
                f"Negative expression value ({val}) for {gene} in {source_label}. "
                "Upload non-negative RNA-seq abundances (TPM, FPKM, or counts + effective_length; explicit 0 is allowed)."
            )
        if length_idx is not None:
            eff_len = parse_signed_float(row[length_idx])
            if val == 0.0:
                contrib = 0.0
            else:
                if eff_len is None or eff_len <= 0:
                    raise ValueError(
                        f"Invalid or non-positive transcript length ({row[length_idx]!r}) for {gene} in {source_label}."
                    )
                contrib = float(val) / (float(eff_len) / 1000.0)
        else:
            contrib = float(val)
        aggregated_nonneg[gene] = aggregated_nonneg.get(gene, 0.0) + contrib

    positive_genes = {g: v for g, v in aggregated_nonneg.items() if v > 0.0}
    if not positive_genes:
        raise ValueError(f"No positive mRNA expression rows were found in {source_label}.")
    # Canonical key order guarantees complete row-order invariance downstream
    aggregated_sorted = {g: aggregated_nonneg[g] for g in sorted(aggregated_nonneg)}
    zero_genes = sorted(g for g, v in aggregated_sorted.items() if v == 0.0)
    if skipped > 0:
        warnings.append(f"RNA-seq ({source_label}): skipped {skipped} non-numeric or malformed rows.")
    return aggregated_sorted, zero_genes, warnings, provenance

class _LimitedBinaryReader(io.RawIOBase):
    """Streaming binary wrapper enforcing `max_bytes` decompressed limit in O(1) memory (`P2-2`)."""

    def __init__(self, raw_stream: Any, max_bytes: int, limit_error_msg: str) -> None:
        self._stream = raw_stream
        self._max_bytes = int(max_bytes)
        self._seen_bytes = 0
        self._err_msg = limit_error_msg

    def readable(self) -> bool:
        return True

    def readinto(self, b: Any) -> int:
        mv = memoryview(b)
        chunk = self._stream.read(len(mv))
        if not chunk:
            return 0
        n = len(chunk)
        self._seen_bytes += n
        if self._seen_bytes > self._max_bytes:
            raise ValueError(self._err_msg)
        mv[:n] = chunk
        return n


def parse_rna_table_from_path_with_provenance(
    path: Path,
    source_label: str = "custom RNA-seq",
    *,
    preserve_zeros: bool = False,
    gene_column: str | None = None,
    value_column: str | None = None,
    length_column: str | None = None,
    input_unit: str = "auto",
    max_decompressed_bytes: int | None = None,
    invalid_gzip_message: str = "Uploaded gzip RNA-seq file is invalid or truncated.",
) -> tuple[dict[str, float], list[str], list[str], dict[str, Any]]:
    """Stream an RNA-seq table (`.gz` or plain text) line-by-line in `O(G_unique)` memory without full-file buffering (`P2-2`)."""
    limit_b = int(max_decompressed_bytes if max_decompressed_bytes is not None else MAX_INLINE_DECOMPRESSED_BYTES)
    warnings: list[str] = []
    p_res = Path(path)
    with p_res.open("rb") as fh_magic:
        magic2 = fh_magic.read(2)
    is_gz = "".join(p_res.suffixes).lower().endswith(".gz") or magic2 == b"\x1f\x8b"

    raw_handle: Any = None
    gz_handle: Any = None
    text_stream: Any = None
    try:
        if is_gz:
            raw_handle = p_res.open("rb")
            gz_handle = gzip.GzipFile(fileobj=raw_handle, mode="rb")
            limited = _LimitedBinaryReader(
                gz_handle,
                limit_b,
                "Compressed inline input expands beyond the safety limit; use file upload streaming.",
            )
            text_stream = io.TextIOWrapper(io.BufferedReader(limited, buffer_size=65536), encoding="utf-8", errors="replace", newline="")
        else:
            raw_handle = p_res.open("rb")
            limited = _LimitedBinaryReader(
                raw_handle,
                max(limit_b, 512 * 1024 * 1024),
                "RNA-seq input file exceeds maximum allowed byte size.",
            )
            text_stream = io.TextIOWrapper(io.BufferedReader(limited, buffer_size=65536), encoding="utf-8", errors="replace", newline="")

        # Peek up to 8192 chars (aligned to complete lines) for dialect sniffing without reading entire file
        sample_lines: list[str] = []
        sample_chars = 0
        while sample_chars < 8192:
            ln = text_stream.readline()
            if not ln:
                break
            if not sample_lines:
                ln = ln.lstrip("\ufeff")
            sample_lines.append(ln)
            sample_chars += len(ln)
        sample_text = "".join(sample_lines).strip(" \n\r\t")
        if not sample_text:
            raise ValueError("RNA-seq input is empty.")

        dialect = sniff_dialect(sample_text)
        chained_lines = itertools.chain(sample_lines, text_stream)
        reader = csv.reader(chained_lines, dialect=dialect)

        first_row: list[str] | None = None
        valid_row_count = 0
        for row in reader:
            if not any(cell.strip() for cell in row) or row[0].lstrip().startswith("#"):
                continue
            valid_row_count += 1
            first_row = row
            break
        if first_row is None:
            raise ValueError("RNA-seq input has no readable rows.")

        first_norm = {cell.strip().lower() for cell in first_row}
        has_header = (
            bool(first_norm & RNA_GENE_HEADERS)
            or bool(first_norm & VALUE_HEADERS)
            or bool(first_norm & LENGTH_HEADERS)
            or (len(first_row) >= 2 and parse_signed_float(first_row[1]) is None)
        )
        header_raw = first_row if has_header else None
        gene_idx, val_idx, length_idx, detected_unit, _formula, provenance = _resolve_rna_columns_and_unit(
            header_raw,
            len(first_row),
            source_label,
            gene_column=gene_column,
            value_column=value_column,
            length_column=length_column,
            input_unit=input_unit,
        )
        if len(provenance.get("candidateValueColumns") or []) > 1 and not value_column:
            warnings.append(
                f"RNA-seq ({source_label}): multiple numeric columns detected ({provenance['candidateValueColumns']}); "
                f"selected '{provenance['selectedValueColumn']}' ({detected_unit.upper()}) by molar unit priority. "
                "Specify valueColumn explicitly to select a different column."
            )
        if detected_unit == "cpm":
            warnings.append(
                f"RNA-seq ({source_label}): inputUnit='cpm' lacks transcript-length normalization; molar target capacity is approximated without gene-length correction."
            )

        max_needed_idx = max([gene_idx, val_idx] + ([length_idx] if length_idx is not None else []))
        aggregated_nonneg: dict[str, float] = {}
        skipped = 0

        def _consume_data_row(d_row: list[str]) -> None:
            nonlocal skipped
            if len(d_row) <= max_needed_idx:
                skipped += 1
                return
            gene = normalize_gene_symbol(d_row[gene_idx])
            val = parse_signed_float(d_row[val_idx])
            if not gene or val is None:
                skipped += 1
                return
            if val < 0:
                raise ValueError(
                    f"Negative expression value ({val}) for {gene} in {source_label}. "
                    "Upload non-negative RNA-seq abundances (TPM, FPKM, or counts + effective_length; explicit 0 is allowed)."
                )
            if length_idx is not None:
                eff_len = parse_signed_float(d_row[length_idx])
                if val == 0.0:
                    contrib = 0.0
                else:
                    if eff_len is None or eff_len <= 0:
                        raise ValueError(
                            f"Invalid or non-positive transcript length ({d_row[length_idx]!r}) for {gene} in {source_label}."
                        )
                    contrib = float(val) / (float(eff_len) / 1000.0)
            else:
                contrib = float(val)
            aggregated_nonneg[gene] = aggregated_nonneg.get(gene, 0.0) + contrib

        if not has_header:
            _consume_data_row(first_row)

        for row in reader:
            if not any(cell.strip() for cell in row) or row[0].lstrip().startswith("#"):
                continue
            valid_row_count += 1
            if valid_row_count > MAX_RNA_INPUT_ROWS:
                raise ValueError(f"RNA-seq input exceeds {MAX_RNA_INPUT_ROWS} rows.")
            _consume_data_row(row)

    except (gzip.BadGzipFile, EOFError, zlib.error) as exc:
        raise ValueError(invalid_gzip_message) from exc
    finally:
        for h_close in (text_stream, gz_handle, raw_handle):
            if h_close is not None:
                with contextlib.suppress(Exception):
                    h_close.close()

    positive_genes = {g: v for g, v in aggregated_nonneg.items() if v > 0.0}
    if not positive_genes:
        raise ValueError(f"No positive mRNA expression rows were found in {source_label}.")
    aggregated_sorted = {g: aggregated_nonneg[g] for g in sorted(aggregated_nonneg)}
    zero_genes = sorted(g for g, v in aggregated_sorted.items() if v == 0.0)
    if skipped > 0:
        warnings.append(f"RNA-seq ({source_label}): skipped {skipped} non-numeric or malformed rows.")
    normalized_tpm = normalize_weights_to_tpm(aggregated_sorted, TPM_TOTAL, preserve_zeros=preserve_zeros)
    return normalized_tpm, zero_genes, warnings, provenance


def parse_rna_table_with_provenance(
    text: str,
    source_label: str = "custom RNA-seq",
    *,
    preserve_zeros: bool = False,
    gene_column: str | None = None,
    value_column: str | None = None,
    length_column: str | None = None,
    input_unit: str = "auto",
) -> tuple[dict[str, float], list[str], list[str], dict[str, Any]]:
    aggregated_nonneg, zero_genes, warnings, provenance = _parse_rna_table_core(
        text,
        source_label,
        gene_column=gene_column,
        value_column=value_column,
        length_column=length_column,
        input_unit=input_unit,
    )
    normalized_tpm = normalize_weights_to_tpm(aggregated_nonneg, TPM_TOTAL, preserve_zeros=preserve_zeros)
    return normalized_tpm, zero_genes, warnings, provenance

def parse_baseline_rna_table(
    text: str,
    source_label: str = "custom RNA-seq",
    *,
    preserve_zeros: bool = False,
    gene_column: str | None = None,
    value_column: str | None = None,
    length_column: str | None = None,
    input_unit: str = "auto",
) -> tuple[dict[str, float], list[str]]:
    """Parse a user-supplied RNA-seq table and sum duplicates with deterministic column/unit selection."""
    normalized_tpm, _zero_genes, warnings, _prov = parse_rna_table_with_provenance(
        text,
        source_label,
        preserve_zeros=preserve_zeros,
        gene_column=gene_column,
        value_column=value_column,
        length_column=length_column,
        input_unit=input_unit,
    )
    return normalized_tpm, warnings

def parse_baseline_rna_payload_with_provenance(
    payload: dict[str, Any],
    *,
    transient_baseline_path: Path | None = None,
    transient_baseline_label: str | None = None,
) -> tuple[dict[str, float] | None, str | None, list[str], list[str], dict[str, Any] | None]:
    """Extract optional Control RNA-seq positive TPM, measured zero-TPM genes, and column/unit provenance."""
    gene_col = str(payload.get("baselineGeneColumn") or "").strip() or None
    val_col = str(payload.get("baselineValueColumn") or "").strip() or None
    len_col = str(payload.get("baselineLengthColumn") or "").strip() or None
    inp_unit = str(payload.get("baselineInputUnit") or "auto").strip() or "auto"

    if isinstance(payload.get("customBaselineTpm"), dict) and payload["customBaselineTpm"]:
        aggregated_dict: dict[str, float] = {}
        for k, v in payload["customBaselineTpm"].items():
            gene = normalize_gene_symbol(str(k))
            if not gene:
                continue
            fval = float(v)
            if fval < 0:
                raise ValueError(f"Negative expression value ({fval}) in customBaselineTpm for {gene}.")
            aggregated_dict[gene] = aggregated_dict.get(gene, 0.0) + fval
        positive_dict = {g: aggregated_dict[g] for g in sorted(aggregated_dict) if aggregated_dict[g] > 0.0}
        if not positive_dict:
            raise ValueError("customBaselineTpm contains no positive expression entries.")
        zero_genes = sorted(g for g, v in aggregated_dict.items() if v == 0.0)
        label = str(payload.get("baselineRnaFileName") or "customBaselineTpm")
        prov = {
            "hasHeader": False,
            "selectedGeneColumn": "dict_key",
            "selectedValueColumn": "dict_value",
            "selectedLengthColumn": None,
            "requestedInputUnit": "tpm",
            "detectedInputUnit": "tpm",
            "conversionFormula": "molar_tpm_scaled_to_1e6",
            "candidateValueColumns": ["dict_value"],
        }
        return normalize_weights_to_tpm(positive_dict, TPM_TOTAL), label, [], zero_genes, prov

    if transient_baseline_path is not None:
        label = transient_baseline_label or transient_baseline_path.name
        norm_tpm, zero_genes, warnings, prov = parse_rna_table_from_path_with_provenance(
            transient_baseline_path,
            label,
            preserve_zeros=False,
            gene_column=gene_col,
            value_column=val_col,
            length_column=len_col,
            input_unit=inp_unit,
            invalid_gzip_message="Uploaded gzip Control RNA-seq file is invalid or truncated.",
        )
        return norm_tpm, label, warnings, zero_genes, prov

    b64 = str(payload.get("baselineRnaBase64") or "").strip()
    fname = str(payload.get("baselineRnaFileName") or "custom_control_rnaseq.csv").strip()
    if b64:
        try:
            raw_bytes = base64.b64decode(b64, validate=True)
        except ValueError as exc:
            raise ValueError("Invalid base64 encoding in baselineRnaBase64.") from exc
        if fname.lower().endswith(".gz"):
            try:
                text = gzip_decompress_limited(raw_bytes).decode("utf-8", errors="replace")
            except (gzip.BadGzipFile, EOFError) as exc:
                raise ValueError("Uploaded gzip Control RNA-seq file is invalid or truncated.") from exc
        else:
            text = raw_bytes.decode("utf-8", errors="replace")
        agg, zero_genes, warnings, prov = _parse_rna_table_core(
            text, fname, gene_column=gene_col, value_column=val_col, length_column=len_col, input_unit=inp_unit
        )
        return normalize_weights_to_tpm(agg, TPM_TOTAL, preserve_zeros=False), fname, warnings, zero_genes, prov

    raw_text = str(payload.get("baselineRnaText") or "").strip()
    if raw_text:
        label = fname if payload.get("baselineRnaFileName") else "pasted Control RNA-seq"
        agg, zero_genes, warnings, prov = _parse_rna_table_core(
            raw_text, label, gene_column=gene_col, value_column=val_col, length_column=len_col, input_unit=inp_unit
        )
        return normalize_weights_to_tpm(agg, TPM_TOTAL, preserve_zeros=False), label, warnings, zero_genes, prov

    return None, None, [], [], None

def parse_baseline_rna_payload_with_zeros(
    payload: dict[str, Any],
    *,
    transient_baseline_path: Path | None = None,
    transient_baseline_label: str | None = None,
) -> tuple[dict[str, float] | None, str | None, list[str], list[str]]:
    tpm_map, label, warnings, zero_genes, _prov = parse_baseline_rna_payload_with_provenance(
        payload,
        transient_baseline_path=transient_baseline_path,
        transient_baseline_label=transient_baseline_label,
    )
    return tpm_map, label, warnings, zero_genes

def active_mirna_stream(mirna_stream: list[str], active_fraction: float) -> list[str]:
    if not mirna_stream:
        return []
    active_size = max(1, int(math.ceil(len(mirna_stream) * active_fraction)))
    return mirna_stream[:active_size]

def normalize_weights_to_tpm(
    weights: dict[str, float],
    target_total: float = TPM_TOTAL,
    *,
    preserve_zeros: bool = False,
) -> dict[str, float]:
    ordered_keys = sorted(weights)
    if preserve_zeros:
        for gene in ordered_keys:
            val = weights[gene]
            if float(val) < 0:
                raise ValueError(f"Negative expression value ({val}) for {gene} cannot be normalized to TPM.")
    positive = {gene: float(weights[gene]) for gene in ordered_keys if float(weights[gene]) > 0}
    if not positive:
        raise ValueError("Selected tissue profile has no positive mRNA expression rows.")
    weight_sum = math.fsum(positive.values())
    if weight_sum <= 0:
        raise ValueError("Selected tissue profile has zero total expression.")
    scale = target_total / weight_sum
    if preserve_zeros:
        return {gene: (float(weights[gene]) * scale if float(weights[gene]) > 0 else 0.0) for gene in ordered_keys}
    return {gene: val * scale for gene, val in positive.items()}

def get_profile(
    conn: sqlite3.Connection,
    tissue_code: str,
    condition: str,
) -> sqlite3.Row | None:
    return conn.execute(
        """
        SELECT profile_id, tissue_code, condition, source_name, source_url, molecule_total, gene_count
        FROM expression_profile
        WHERE tissue_code = ? AND condition = ?
        """,
        (tissue_code, condition),
    ).fetchone()

def load_mrna_profile(
    conn: sqlite3.Connection,
    profile_id: int,
    total_molecules: int,
    seed: int = 0,
    *,
    include_molecule_stream: bool = True,
) -> tuple[dict[str, dict[str, Any]], dict[str, int]]:
    rows = conn.execute(
        """
        SELECT gene_symbol, tpm, virtual_count, expression_rank
        FROM mrna_expression
        WHERE profile_id = ? AND tpm > 0
        """,
        (profile_id,),
    ).fetchall()
    if not rows:
        raise ValueError("Selected tissue profile has no mRNA expression rows.")

    weights = {row["gene_symbol"]: float(row["tpm"]) for row in rows}
    return build_mrna_profile_from_weights(
        weights,
        total_molecules,
        seed=seed,
        include_molecule_stream=include_molecule_stream,
    )

_MRNA_PROFILE_CACHE: dict[tuple[str, int, int, float, bool], tuple[dict[str, dict[str, Any]], dict[str, int]]] = {}
_MRNA_PROFILE_LOCK = threading.Lock()

def build_mrna_profile_from_weights(
    weights: dict[str, float],
    total_molecules: int,
    seed: int = 0,
    *,
    min_viable_tpm: float = DEFAULT_MIN_VIABLE_TPM,
    include_molecule_stream: bool = True,
) -> tuple[dict[str, dict[str, Any]], dict[str, int]]:
    """Allocate virtual mRNA molecules from TPM (skipping discrete 1-by-1 heap stream when `include_molecule_stream=False`)."""
    cache_sig = hashlib.blake2b(
        repr(sorted((str(k), float(v)) for k, v in weights.items())).encode("utf-8"),
        digest_size=16,
    ).hexdigest()
    cache_key = (cache_sig, int(total_molecules), int(seed), float(min_viable_tpm), bool(include_molecule_stream))
    with _MRNA_PROFILE_LOCK:
        cached_entry = _MRNA_PROFILE_CACHE.get(cache_key)
    if cached_entry is not None:
        tmpl_prof, tmpl_ranks = cached_entry
        return {g: dict(st) for g, st in tmpl_prof.items()}, dict(tmpl_ranks)

    baseline_tpm = normalize_weights_to_tpm(weights, TPM_TOTAL)
    counts = largest_remainder_counts(baseline_tpm, total_molecules, min_positive=False)

    if min_viable_tpm > 0 and total_molecules >= max(1000, len(baseline_tpm) * 2):
        missing_viable = sorted(
            gene for gene, tpm in baseline_tpm.items() if tpm >= min_viable_tpm and counts.get(gene, 0) == 0
        )
        if missing_viable:
            donors = sorted(
                (gene for gene, c in counts.items() if c > 2),
                key=lambda gene: (-counts[gene], -baseline_tpm[gene], gene),
            )
            if donors:
                d_idx = 0
                for gene in missing_viable:
                    attempts = 0
                    while attempts < len(donors) and counts[donors[d_idx % len(donors)]] <= 2:
                        d_idx += 1
                        attempts += 1
                    if attempts >= len(donors):
                        break
                    donor = donors[d_idx % len(donors)]
                    counts[donor] -= 1
                    counts[gene] = 1
                    d_idx += 1

    molecule_ids_by_gene: dict[str, list[int]] = {}
    if include_molecule_stream:
        mrna_stream = ranked_molecule_stream(counts, stable_seed("mrna_stream", seed))
        for mol_id, gene in enumerate(mrna_stream):
            molecule_ids_by_gene.setdefault(gene, []).append(mol_id)
        ordered_genes = sorted(
            baseline_tpm,
            key=lambda gene: (
                molecule_ids_by_gene[gene][0] if gene in molecule_ids_by_gene else total_molecules + 1,
                -counts.get(gene, 0),
                -baseline_tpm[gene],
                gene,
            ),
        )
    else:
        ordered_genes = sorted(
            baseline_tpm,
            key=lambda gene: (-counts.get(gene, 0), -baseline_tpm[gene], gene),
        )
    ranks = {gene: idx + 1 for idx, gene in enumerate(ordered_genes)}
    profile: dict[str, dict[str, Any]] = {
        gene: {
            "original_tpm": baseline_tpm[gene],
            "raw_input_tpm": float(weights[gene]),
            "virtual_count": counts.get(gene, 0),
            "remaining": counts.get(gene, 0),
            "matched": 0,
            "repression_sum": None,
            "molecule_ids": tuple(molecule_ids_by_gene.get(gene, ())) if include_molecule_stream else (),
        }
        for gene in baseline_tpm
    }
    with _MRNA_PROFILE_LOCK:
        _MRNA_PROFILE_CACHE.pop(cache_key, None)
        _MRNA_PROFILE_CACHE[cache_key] = (profile, ranks)
        while len(_MRNA_PROFILE_CACHE) > 16:
            _MRNA_PROFILE_CACHE.pop(next(iter(_MRNA_PROFILE_CACHE)), None)
    return {g: dict(st) for g, st in profile.items()}, dict(ranks)

def calculate_matched_expression_rows(
    mrna_profile: dict[str, dict[str, Any]],
    repression_strength: float = DEFAULT_REPRESSION_STRENGTH,
    repression_mode: str = "fixed",
) -> tuple[list[dict[str, Any]], dict[str, float]]:
    repression = parse_repression_strength(repression_strength)
    mode = parse_repression_mode(repression_mode, default="fixed")
    original_tpm_total = sum(float(state["original_tpm"]) for state in mrna_profile.values())
    original_virtual_total = sum(int(state["virtual_count"]) for state in mrna_profile.values())
    if original_tpm_total <= 0 or original_virtual_total <= 0:
        raise ValueError("The mRNA background has no positive expression units.")

    matched_units_by_gene: dict[str, float] = {}
    baseline_units_by_gene: dict[str, float] = {}
    eff_rep_by_gene: dict[str, float] = {}
    for gene, state in mrna_profile.items():
        baseline_units = float(state["original_tpm"]) / original_tpm_total * original_virtual_total
        virtual_count = int(state["virtual_count"])
        matched = int(state["matched"])
        if matched < 0 or matched > virtual_count:
            raise ValueError(f"Invalid matched molecule count ({matched}/{virtual_count}) for {gene}.")
        if state.get("continuous_surviving_fraction") is not None:
            surv_frac = max(0.01, min(1.0, float(state["continuous_surviving_fraction"])))
            matched_units = baseline_units * surv_frac
            eff_rep_sum = baseline_units * (1.0 - surv_frac)
        else:
            if mode != "fixed" and state.get("repression_sum") is not None:
                eff_rep_sum = min(virtual_count * 0.99, max(0.0, float(state["repression_sum"])))
            else:
                eff_rep_sum = repression * matched
            if virtual_count > 0:
                matched_units = baseline_units * (1.0 - eff_rep_sum / virtual_count)
            else:
                matched_units = baseline_units
        eff_rep_by_gene[gene] = eff_rep_sum
        baseline_units_by_gene[gene] = baseline_units
        matched_units_by_gene[gene] = matched_units

    matched_virtual_total = sum(matched_units_by_gene.values())
    if matched_virtual_total <= 0:
        raise ValueError("All virtual mRNA molecules were depleted; matched-state TPM cannot be calculated.")

    rows: list[dict[str, Any]] = []
    for gene, state in sorted(
        mrna_profile.items(),
        key=lambda item: (-float(item[1]["original_tpm"]), item[0]),
    ):
        virtual_count = int(state["virtual_count"])
        matched = int(state["matched"])
        baseline_tpm = float(state["original_tpm"]) / original_tpm_total * TPM_TOTAL
        rows.append(
            {
                "Gene_Symbol": gene,
                "original_tpm": baseline_tpm,
                "matched_state_tpm": matched_units_by_gene[gene] / matched_virtual_total * TPM_TOTAL,
                "baseline_molecule_units": baseline_units_by_gene[gene],
                "matched_molecule_units": matched_units_by_gene[gene],
                "virtual_count": virtual_count,
                "matched_molecules": matched,
                "effective_repression_sum": eff_rep_by_gene[gene],
                "matched_fraction": matched / virtual_count if virtual_count else 0.0,
            }
        )
    return rows, {
        "originalTpmTotal": TPM_TOTAL,
        "originalVirtualMrnaMolecules": float(original_virtual_total),
        "matchedVirtualMrnaMolecules": matched_virtual_total,
        "repressionStrength": repression,
        "repressionMode": mode,
    }

def compute_correction_and_data_a(
    expression_rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, float], dict[str, float], dict[str, float]]:
    """Compute multiplicative gene-wise correction parameter R_g and Data A (in TPM)."""
    if not expression_rows:
        raise ValueError("Expression rows are empty; Data A and correction R cannot be calculated.")

    correction_r: dict[str, float] = {}
    unnormalized_a: dict[str, float] = {}
    for row in expression_rows:
        gene = str(row["Gene_Symbol"])
        baseline_tpm = float(row["original_tpm"])
        matched_tpm = float(row["matched_state_tpm"])
        if matched_tpm <= 0:
            raise ValueError(f"Matched-state TPM is non-positive for {gene}; correction R is undefined.")
        r_gene = baseline_tpm / matched_tpm
        correction_r[gene] = r_gene
        unnormalized_a[gene] = matched_tpm * r_gene

    total_unnormalized = sum(unnormalized_a.values())
    if total_unnormalized <= 0:
        raise ValueError("Corrected Data A TPM sum is non-positive.")

    data_a_rows: list[dict[str, Any]] = []
    data_a_map: dict[str, float] = {}
    absolute_differences: list[float] = []
    for row in expression_rows:
        gene = str(row["Gene_Symbol"])
        baseline_tpm = float(row["original_tpm"])
        matched_tpm = float(row["matched_state_tpm"])
        data_a_tpm = unnormalized_a[gene] / total_unnormalized * TPM_TOTAL
        data_a_map[gene] = data_a_tpm
        abs_diff = abs(data_a_tpm - baseline_tpm)
        absolute_differences.append(abs_diff)
        data_a_rows.append(
            {
                "Gene_Symbol": gene,
                "dataA_tpm": round(data_a_tpm, 8),
                "correction_R": round(correction_r[gene], 12),
                "matched_state_tpm": round(matched_tpm, 8),
                "baseline_tpm": round(baseline_tpm, 8),
                "absolute_tpm_difference": round(abs_diff, 12),
                "baseline_molecule_units": round(float(row["baseline_molecule_units"]), 12),
                "matched_molecule_units": round(float(row["matched_molecule_units"]), 12),
                "virtual_count": int(row["virtual_count"]),
                "matched_molecules": int(row["matched_molecules"]),
                "matched_fraction": round(float(row["matched_fraction"]), 8),
            }
        )

    summary = {
        "dataATpmTotal": sum(data_a_map.values()),
        "dataAMaxAbsTpmDifference": max(absolute_differences, default=0.0),
        "dataAMeanAbsTpmDifference": (
            sum(absolute_differences) / len(absolute_differences) if absolute_differences else 0.0
        ),
        "maxCorrectionR": max(correction_r.values(), default=1.0),
        "minCorrectionR": min(correction_r.values(), default=1.0),
    }
    return data_a_rows, correction_r, data_a_map, summary

def release_matching_effect(
    expression_rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, float]]:
    """Backward-compatible wrapper returning Data A via multiplicative correction R."""
    data_a_rows, _correction_r, _data_a_map, summary = compute_correction_and_data_a(expression_rows)
    compat_rows = [
        {
            **row,
            "deltaData1_tpm": row["dataA_tpm"],
            "original_tpm": row["baseline_tpm"],
        }
        for row in data_a_rows
    ]
    return compat_rows, {
        "deltaData1TpmTotal": summary["dataATpmTotal"],
        "deltaData1MaxAbsTpmDifference": summary["dataAMaxAbsTpmDifference"],
        "deltaData1MeanAbsTpmDifference": summary["dataAMeanAbsTpmDifference"],
    }

def apply_correction_for_data_b(
    expression_rows: list[dict[str, Any]],
    correction_r: dict[str, float],
    data_a: dict[str, float],
    matched_data_a: dict[str, int] | None = None,
    corrected_virtual_mrna_a: float | None = None,
    repression_data_a: dict[str, float] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], dict[str, float]]:
    """Apply Preparation State correction parameter R_g to perturbed matched TPM to obtain Data B.

    When matched_data_a is provided, genes whose matched virtual molecule counts (and effective
    repression sums) are identical between Data A and Data B are locked to an exact proportional
    baseline, removing IEEE-754 rounding tie-noise and global TPM closure drift from
    fold_change / log2_fold_change while preserving sum(Data B TPM) == 1,000,000.
    """
    if not expression_rows:
        raise ValueError("Perturbed expression rows are empty; Data B cannot be calculated.")

    raw_unnormalized_b: dict[str, float] = {}
    unchanged_genes: set[str] = set()
    unchanged_w_sum = 0.0
    unchanged_a_sum = 0.0

    for row in expression_rows:
        gene = str(row["Gene_Symbol"])
        matched_tpm_b = float(row["matched_state_tpm"])
        r_gene = float(correction_r.get(gene, 1.0))
        w_b = matched_tpm_b * r_gene
        raw_unnormalized_b[gene] = w_b
        if matched_data_a is not None and gene in matched_data_a:
            matched_b = int(row["matched_molecules"])
            matched_a = int(matched_data_a[gene])
            same_rep = True
            if repression_data_a is not None and gene in repression_data_a and "effective_repression_sum" in row:
                same_rep = abs(float(row["effective_repression_sum"]) - float(repression_data_a[gene])) <= 1e-12
            tpm_a = float(data_a.get(gene, row["original_tpm"]))
            if matched_b == matched_a and same_rep and tpm_a > 0:
                unchanged_genes.add(gene)
                unchanged_w_sum += w_b
                unchanged_a_sum += tpm_a

    scale_ref: float | None = None
    if matched_data_a is not None:
        if unchanged_a_sum > 0 and unchanged_w_sum > 0:
            scale_ref = unchanged_w_sum / unchanged_a_sum
        elif corrected_virtual_mrna_a is not None and corrected_virtual_mrna_a > 0:
            total_matched_units_b = sum(float(row.get("matched_molecule_units", 0.0)) for row in expression_rows)
            if total_matched_units_b > 0:
                scale_ref = float(corrected_virtual_mrna_a) / total_matched_units_b

    unnormalized_b: dict[str, float] = {}
    for row in expression_rows:
        gene = str(row["Gene_Symbol"])
        if scale_ref is not None and gene in unchanged_genes:
            tpm_a = float(data_a.get(gene, row["original_tpm"]))
            unnormalized_b[gene] = tpm_a * scale_ref
        else:
            unnormalized_b[gene] = raw_unnormalized_b[gene]

    total_unnormalized_b = sum(unnormalized_b.values())
    if total_unnormalized_b <= 0:
        raise ValueError("Corrected Data B TPM sum is non-positive.")

    gamma = (scale_ref * TPM_TOTAL / total_unnormalized_b) if (scale_ref is not None and scale_ref > 0) else 1.0

    data_b_map: dict[str, float] = {}
    data_b_rows: list[dict[str, Any]] = []
    changed_1_5x_rows: list[dict[str, Any]] = []
    changed_2_0x_rows: list[dict[str, Any]] = []

    for row in expression_rows:
        gene = str(row["Gene_Symbol"])
        tpm_a = float(data_a.get(gene, row["original_tpm"]))
        tpm_b = unnormalized_b[gene] / total_unnormalized_b * TPM_TOTAL
        data_b_map[gene] = tpm_b
        r_gene = float(correction_r.get(gene, 1.0))
        matched_b = int(row["matched_molecules"])
        virtual_count = int(row["virtual_count"])
        matched_a = int(matched_data_a.get(gene, 0)) if matched_data_a is not None else 0
        is_unchanged_molecule = matched_data_a is not None and (
            gene in unchanged_genes or (matched_b == matched_a and tpm_a == 0 and tpm_b == 0)
        )

        if is_unchanged_molecule or (tpm_a == 0 and tpm_b == 0):
            direction = "unchanged"
            fold = 1.0
            log2_fc = 0.0
        elif tpm_a <= 0:
            direction = "up"
            fold = math.inf
            log2_fc = math.inf
        elif tpm_b <= 0:
            direction = "down"
            fold = math.inf
            log2_fc = -math.inf
        else:
            reg_ratio = (tpm_b / tpm_a) / gamma
            if abs(reg_ratio - 1.0) <= 1e-11:
                direction = "unchanged"
                fold = 1.0
                log2_fc = 0.0
            elif reg_ratio > 1.0:
                direction = "up"
                fold = reg_ratio
                log2_fc = math.log2(reg_ratio)
            else:
                direction = "down"
                fold = 1.0 / reg_ratio
                log2_fc = math.log2(reg_ratio)

        fold_out: float | str = round(fold, 8) if math.isfinite(fold) else "inf"
        log2_out: float | str = round(log2_fc, 8) if math.isfinite(log2_fc) else ("inf" if log2_fc > 0 else "-inf")

        if tpm_a == 0 and tpm_b == 0:
            comp_log2_out: float | str = 0.0
        elif tpm_a <= 0:
            comp_log2_out = "inf"
        elif tpm_b <= 0:
            comp_log2_out = "-inf"
        else:
            comp_log2_out = round(math.log2(tpm_b / tpm_a), 8)

        full_row = {
            "Gene_Symbol": gene,
            "dataA_tpm": round(tpm_a, 8),
            "dataB_tpm": round(tpm_b, 8),
            "direction": direction,
            "fold_change": fold_out,
            "log2_fold_change": log2_out,
            "compositional_tpm_log2fc": comp_log2_out,
            "compositional_closure_gamma": round(gamma, 10),
            "correction_R": round(r_gene, 8),
            "matched_state_tpm_dataB": round(float(row["matched_state_tpm"]), 8),
            "matched_molecules_dataA": matched_a,
            "matched_molecules_dataB": matched_b,
            "virtual_count": virtual_count,
        }
        data_b_rows.append(full_row)

        if fold >= 1.5 - 1e-12:
            change_entry = {
                "Gene_Symbol": gene,
                "dataA_tpm": round(tpm_a, 8),
                "dataB_tpm": round(tpm_b, 8),
                "direction": direction,
                "fold_change": fold_out,
                "log2_fold_change": log2_out,
                "compositional_tpm_log2fc": comp_log2_out,
                "correction_R": round(r_gene, 8),
                "matched_molecules_dataA": matched_a,
                "matched_molecules_dataB": matched_b,
                "virtual_count": virtual_count,
            }
            changed_1_5x_rows.append(change_entry)
            if fold >= 2.0 - 1e-12:
                changed_2_0x_rows.append(dict(change_entry))

    sort_key = lambda item: (
        -(round(float(item["fold_change"]), 6) if item["fold_change"] != "inf" else math.inf),
        -abs(int(item["matched_molecules_dataB"]) - int(item["matched_molecules_dataA"])),
        -max(float(item["dataA_tpm"]), float(item["dataB_tpm"])),
        str(item["Gene_Symbol"]),
    )
    changed_1_5x_rows.sort(key=sort_key)
    changed_2_0x_rows.sort(key=sort_key)
    return data_b_rows, changed_1_5x_rows, changed_2_0x_rows, data_b_map

def target_families_for_mirna(
    conn: sqlite3.Connection,
    canonical_name: str,
    include_fallback: bool = False,
) -> list[str]:
    rows = conn.execute(
        """
        SELECT targetscan_family
        FROM targetscan_family_member
        WHERE canonical_name = ?
        ORDER BY targetscan_family
        """,
        (canonical_name,),
    ).fetchall()
    families = [str(row[0]) for row in rows]
    _ = include_fallback  # retained for API compatibility with older callers
    return families

def seed_family_members_for_mirna(
    conn: sqlite3.Connection,
    canonical_name: str,
) -> tuple[list[str], list[str]]:
    """Return (targetscan_families, human_canonical_members) sharing the seed family with canonical_name."""
    families = target_families_for_mirna(conn, canonical_name)
    if not families:
        return [], [canonical_name]
    placeholders = ",".join("?" for _ in families)
    rows = conn.execute(
        f"""
        SELECT DISTINCT canonical_name
        FROM targetscan_family_member
        WHERE targetscan_family IN ({placeholders})
          AND canonical_name GLOB 'hsa-*'
        ORDER BY canonical_name
        """,
        families,
    ).fetchall()
    members = [str(row[0]) for row in rows]
    if canonical_name not in members:
        members.append(canonical_name)
        members.sort()
    return families, members

_LOCUS_NUMBERED_ARM_RE = re.compile(r"^(hsa-(?:miR|let)-\d+[a-z]*)-(\d+)-(5p|3p)(?:\.\d+)?$", re.IGNORECASE)
_BASE_MIRNA_ARM_RE = re.compile(r"^(hsa-(?:miR|let)-[A-Za-z0-9-]+?)(?:-(5p|3p))?(?:\.\d+)?$", re.IGNORECASE)

def mirna_precursor_stem(canonical_name: str) -> str:
    """Strip only -5p / -3p arm and .1 / .2 5'-isomiR suffix, NEVER stripping -1 / -2 / -3 genomic locus indices."""
    stem = canonical_name.strip()
    if "." in stem:
        stem = stem.split(".", 1)[0]
    for suffix in ("-5p", "-3p"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    return stem

def _multi_locus_base_key(canonical_name: str) -> str:
    clean = canonical_name.strip()
    m_loc = _LOCUS_NUMBERED_ARM_RE.match(clean)
    if m_loc:
        return m_loc.group(1)
    return mirna_precursor_stem(clean)

def resolve_precursor_loci_for_mirna(
    conn: sqlite3.Connection,
    canonical_name: str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, int]]:
    """Resolve (encoding_loci_for_canonical, all_family_loci, arm_to_total_encoding_loci_count).

    Ensures distinct chromosomal precursor genes (e.g., MIR16-1 on 13q14.2 vs MIR16-2 on 3q25.33)
    are never merged into a single hairpin locus, and tracks shared mature arms encoded by K >= 2 loci.
    """
    base_key = _multi_locus_base_key(canonical_name)
    curated = HUMAN_MULTI_LOCUS_PRECURSORS.get(base_key)
    if curated is not None:
        cat_rows = conn.execute(
            "SELECT canonical_name FROM mirna_catalog WHERE canonical_name = ? OR canonical_name GLOB ?",
            (base_key, f"{base_key}-*"),
        ).fetchall()
        present = {str(r[0]) for r in cat_rows} | {canonical_name}
        all_loci: list[dict[str, Any]] = []
        for entry in curated:
            arms = [a for a in entry["arms"] if a in present]
            if arms:
                all_loci.append(
                    {
                        "locusId": str(entry["locusId"]),
                        "cytoband": str(entry.get("cytoband") or ""),
                        "arms": sorted(set(arms)),
                    }
                )
        if all_loci:
            arm_counts: dict[str, int] = Counter()
            for loc in all_loci:
                for a in loc["arms"]:
                    arm_counts[a] += 1
            encoding = [loc for loc in all_loci if canonical_name in loc["arms"]]
            if not encoding:
                encoding = [all_loci[0]]
            return encoding, all_loci, dict(arm_counts)

    # General catalog-driven resolver (handles both single-locus precursors and any synthetic/unlisted -1/-2 loci)
    cat_rows = conn.execute(
        "SELECT canonical_name FROM mirna_catalog WHERE canonical_name = ? OR canonical_name GLOB ? ORDER BY canonical_name",
        (base_key, f"{base_key}-*"),
    ).fetchall()
    candidates = [str(r[0]) for r in cat_rows if _multi_locus_base_key(str(r[0])) == base_key]
    if canonical_name not in candidates:
        candidates.append(canonical_name)
        candidates.sort()

    numbered_by_idx: dict[str, list[str]] = {}
    unnumbered_arms: list[str] = []
    for cand in candidates:
        m_loc = _LOCUS_NUMBERED_ARM_RE.match(cand)
        if m_loc:
            numbered_by_idx.setdefault(m_loc.group(2), []).append(cand)
        else:
            unnumbered_arms.append(cand)

    if numbered_by_idx:
        # Build distinct loci per numbered index; unnumbered opposite-strand mature arms are shared across loci
        all_indices = sorted(numbered_by_idx.keys(), key=lambda x: int(x))
        if "1" not in numbered_by_idx and any(
            mirna_precursor_stem(u) == base_key and any(c.endswith("-3p") for v in numbered_by_idx.values() for c in v) and u.endswith("-3p")
            or mirna_precursor_stem(u) == base_key and any(c.endswith("-5p") for v in numbered_by_idx.values() for c in v) and u.endswith("-5p")
            for u in unnumbered_arms
        ):
            all_indices = ["1"] + all_indices
        shared_across_all = []
        locus1_specific = []
        numbered_arm_sides = {
            _LOCUS_NUMBERED_ARM_RE.match(c).group(3).lower()
            for v in numbered_by_idx.values()
            for c in v
            if _LOCUS_NUMBERED_ARM_RE.match(c)
        }
        for u in unnumbered_arms:
            u_side = "5p" if "-5p" in u.lower() else ("3p" if "-3p" in u.lower() else "")
            if u_side and u_side in numbered_arm_sides and "1" not in numbered_by_idx:
                locus1_specific.append(u)
            else:
                shared_across_all.append(u)
        all_loci = []
        for idx_str in all_indices:
            loc_arms = list(numbered_by_idx.get(idx_str, [])) + list(shared_across_all)
            if idx_str == "1":
                loc_arms.extend(locus1_specific)
            all_loci.append(
                {
                    "locusId": f"{base_key.upper().replace('HSA-', '')}-{idx_str}",
                    "cytoband": "",
                    "arms": sorted(set(loc_arms)),
                }
            )
        arm_counts = Counter()
        for loc in all_loci:
            for a in loc["arms"]:
                arm_counts[a] += 1
        encoding = [loc for loc in all_loci if canonical_name in loc["arms"]] or [all_loci[0]]
        return encoding, all_loci, dict(arm_counts)

    # Pure single-locus precursor hairpin (e.g., hsa-miR-18a-5p + hsa-miR-18a-3p)
    exact_stem = mirna_precursor_stem(canonical_name)
    single_arms = sorted({c for c in candidates if mirna_precursor_stem(c) == exact_stem} | {canonical_name})
    single_locus = {
        "locusId": exact_stem.upper().replace("HSA-", ""),
        "cytoband": "",
        "arms": single_arms,
    }
    return [single_locus], [single_locus], {a: 1 for a in single_arms}

def stem_sister_arms_for_mirna(conn: sqlite3.Connection, canonical_name: str) -> list[str]:
    """Return mature miRNAs (-5p and -3p arms) transcribed from the same single genomic precursor locus."""
    encoding_loci, _all_loci, _arm_counts = resolve_precursor_loci_for_mirna(conn, canonical_name)
    return list(encoding_loci[0]["arms"])

def _validate_non_negative_integer_count(raw_val: Any, field_label: str) -> int:
    """Strictly validate that a replicate read count is a finite, non-negative exact integer."""
    if isinstance(raw_val, bool) or raw_val is None:
        raise ValueError(f"{field_label} must contain non-negative integer read counts (got {raw_val!r}).")
    if isinstance(raw_val, int):
        if raw_val < 0:
            raise ValueError(f"{field_label} cannot contain negative counts (got {raw_val}).")
        return raw_val
    if isinstance(raw_val, str):
        s_val = raw_val.strip()
        if not s_val or not re.fullmatch(r"[+]?\d+", s_val):
            raise ValueError(
                f"{field_label} requires exact non-negative integer read counts; normalized/decimal values ({raw_val!r}) are not allowed."
            )
        return int(s_val)
    if isinstance(raw_val, float):
        if not math.isfinite(raw_val) or raw_val < 0.0 or not raw_val.is_integer():
            raise ValueError(
                f"{field_label} requires exact non-negative integer read counts; non-integer/negative float ({raw_val!r}) is not allowed."
            )
        return int(raw_val)
    raise ValueError(f"{field_label} must contain non-negative integer read counts (got {raw_val!r}).")

_STUDENT_T_CRIT_975_TABLE: dict[int, float] = {
    1: 12.7062047364,
    2: 4.3026527299,
    3: 3.1824463053,
    4: 2.7764451052,
    5: 2.5705818356,
    6: 2.4469118511,
    7: 2.3646242516,
    8: 2.3060041352,
    9: 2.2621571628,
    10: 2.2281388520,
    11: 2.2009851601,
    12: 2.1788128297,
    13: 2.1603686565,
    14: 2.1447866879,
    15: 2.1314495456,
    16: 2.1199052992,
    17: 2.1098155778,
    18: 2.1009220402,
    19: 2.0930240544,
    20: 2.0859634473,
    25: 2.0595385528,
    30: 2.0422724563,
}

def _student_t_crit_975(df: int) -> float:
    """Two-sided 95% Student-t critical value t_{0.975, df} with exact table for small df and Cornish-Fisher expansion."""
    if df < 1:
        raise ValueError(f"Student-t degrees of freedom must be >= 1 (got {df}).")
    if df in _STUDENT_T_CRIT_975_TABLE:
        return _STUDENT_T_CRIT_975_TABLE[df]
    z = 1.959963984540054
    g1 = (z**3 + z) / 4.0
    g2 = (5.0 * z**5 + 16.0 * z**3 + 3.0 * z) / 96.0
    g3 = (3.0 * z**7 + 19.0 * z**5 + 17.0 * z**3 - 15.0 * z) / 384.0
    inv_df = 1.0 / float(df)
    return z + g1 * inv_df + g2 * (inv_df**2) + g3 * (inv_df**3)

def _parse_sister_arm_replicate_counts(
    conn: sqlite3.Connection,
    raw_rep_counts: Any,
    unique_arm_by_locus: dict[str, list[str]],
) -> dict[str, list[int]] | None:
    """Normalize optional per-sample integer sister-arm counts into {locusId: [int_rep_1, ...]}."""
    if raw_rep_counts is None:
        return None
    if isinstance(raw_rep_counts, str):
        s_raw = raw_rep_counts.strip()
        if not s_raw:
            return None
        try:
            raw_rep_counts = json.loads(s_raw)
        except json.JSONDecodeError as exc:
            raise ValueError("sisterArmReplicateCounts JSON could not be parsed.") from exc
    arm_to_lid: dict[str, str] = {}
    for lid, uarms in unique_arm_by_locus.items():
        arm_to_lid[lid.upper()] = lid
        for ua in uarms:
            arm_to_lid[ua] = lid
            arm_to_lid[ua.lower()] = lid

    per_locus_lists: dict[str, list[int]] = {}
    if isinstance(raw_rep_counts, dict):
        for k_raw, v_list in raw_rep_counts.items():
            if not isinstance(v_list, (list, tuple)):
                raise ValueError(
                    f"sisterArmReplicateCounts[{k_raw!r}] must be a list of per-replicate non-negative integer counts."
                )
            k_str = str(k_raw).strip()
            lid_hit = arm_to_lid.get(k_str) or arm_to_lid.get(k_str.upper()) or arm_to_lid.get(k_str.lower())
            if lid_hit is None:
                try:
                    c_m = canonical_from_payload(conn, k_str)
                    lid_hit = arm_to_lid.get(c_m)
                except ValueError:
                    lid_hit = None
            if lid_hit is None:
                continue
            vals_int = [
                _validate_non_negative_integer_count(x, f"sisterArmReplicateCounts[{k_str!r}][{idx_v}]")
                for idx_v, x in enumerate(v_list)
            ]
            if lid_hit in per_locus_lists and len(per_locus_lists[lid_hit]) == len(vals_int):
                per_locus_lists[lid_hit] = [a + b for a, b in zip(per_locus_lists[lid_hit], vals_int)]
            else:
                per_locus_lists[lid_hit] = vals_int
    elif isinstance(raw_rep_counts, list) and raw_rep_counts and all(isinstance(d, dict) for d in raw_rep_counts):
        n_reps = len(raw_rep_counts)
        for lid in unique_arm_by_locus:
            per_locus_lists[lid] = [0] * n_reps
        for r_idx, d in enumerate(raw_rep_counts):
            for k_raw, x_val in d.items():
                k_str = str(k_raw).strip()
                lid_hit = arm_to_lid.get(k_str) or arm_to_lid.get(k_str.upper()) or arm_to_lid.get(k_str.lower())
                if lid_hit is None:
                    try:
                        c_m = canonical_from_payload(conn, k_str)
                        lid_hit = arm_to_lid.get(c_m)
                    except ValueError:
                        lid_hit = None
                if lid_hit is not None and lid_hit in per_locus_lists:
                    per_locus_lists[lid_hit][r_idx] += _validate_non_negative_integer_count(
                        x_val, f"sisterArmReplicateCounts[{r_idx}][{k_str!r}]"
                    )
    else:
        raise ValueError("sisterArmReplicateCounts must be a dict mapping locus/sister-arm to integer count lists.")
    if not per_locus_lists:
        return None
    lengths = {len(v) for v in per_locus_lists.values() if v}
    if len(lengths) != 1:
        raise ValueError("sisterArmReplicateCounts lists must have equal replicate length across loci.")
    return per_locus_lists

def _wilson_jeffreys_interval_95(k_del: float, n_tot: float, n_del_loci: int, n_intact_loci: int) -> tuple[float, float, float]:
    pseudocount = 0.5
    a_post = k_del + pseudocount * max(1, n_del_loci)
    b_post = max(0.0, n_tot - k_del) + pseudocount * max(1, n_intact_loci)
    n_post = a_post + b_post
    p_hat = a_post / max(1e-9, n_post)
    z95 = 1.959964
    denom_w = 1.0 + (z95 * z95) / n_post
    center_w = (p_hat + (z95 * z95) / (2.0 * n_post)) / denom_w
    half_w = (
        z95
        * math.sqrt(max(0.0, p_hat * (1.0 - p_hat) / n_post + (z95 * z95) / (4.0 * n_post * n_post)))
        / denom_w
    )
    return (
        max(0.001, min(0.999, p_hat)),
        max(0.0, center_w - half_w),
        min(1.0, center_w + half_w),
    )

def compute_locus_ko_retention_and_diagnostics(
    conn: sqlite3.Connection,
    canonical_name: str,
    *,
    all_loci: bool = False,
    locus_id: str | None = None,
    locus_share: float | None = None,
    raw_base_weights: dict[str, float] | None = None,
    locus_share_mode: str = "auto",
    sister_arm_replicate_counts: Any = None,
) -> tuple[dict[str, float], list[dict[str, Any]], list[dict[str, Any]], dict[str, int], bool, dict[str, Any]]:
    """Compute per-mature-miRNA remaining abundance multipliers in [0, 1] and locus-contribution provenance.

    Separates:
    - Deleted locus-unique opposite/passenger arms (retention = 0.0, deterministically identifiable).
    - Intact locus-unique opposite/passenger arms (untouched, retention = 1.0, deterministically identifiable).
    - Multi-locus shared mature arms, separating three distinct uncertainty layers when sister-arm reads exist:
      (a) countSamplingInterval95 (pooled integer binomial/Jeffreys count error),
      (b) betweenReplicateVariation (inter-sample dispersion across integer replicate pairs when provided),
      (c) conversionAssumptionSensitivityRange (3p->5p relative processing/stability factor kappa in [0.25, 4.0]
          plus wide prior-free sensitivity grid).
    """
    delete_all_loci = bool(all_loci)
    encoding_loci, family_loci, arm_counts = resolve_precursor_loci_for_mirna(conn, canonical_name)
    req_locus = (locus_id or "").strip().upper()
    ambiguous_default_used = False
    if delete_all_loci or req_locus in {"ALL", "ALL_LOCI"}:
        deleted_loci = list(encoding_loci)
    elif req_locus:
        matched = [loc for loc in family_loci if str(loc["locusId"]).upper() == req_locus]
        if not matched:
            valid = ", ".join(str(loc["locusId"]) for loc in family_loci)
            raise ValueError(f"Unknown precursor locus '{locus_id}' for {canonical_name}. Valid loci: {valid}")
        deleted_loci = matched
    else:
        deleted_loci = [encoding_loci[0]]
        if len(encoding_loci) > 1:
            ambiguous_default_used = True

    deleted_ids = {str(loc["locusId"]) for loc in deleted_loci}
    intact_loci = [loc for loc in family_loci if str(loc["locusId"]) not in deleted_ids]

    deleted_counts_per_arm: Counter[str] = Counter()
    for loc in deleted_loci:
        for arm in loc["arms"]:
            deleted_counts_per_arm[arm] += 1

    # Classify unique opposite arms per locus to check empirical sister-arm identifiability
    unique_arm_by_locus: dict[str, list[str]] = {}
    for loc in family_loci:
        lid = str(loc["locusId"])
        unique_arm_by_locus[lid] = [a for a in loc["arms"] if int(arm_counts.get(a, 1)) == 1]

    parsed_rep_locus_counts = _parse_sister_arm_replicate_counts(conn, sister_arm_replicate_counts, unique_arm_by_locus)

    deleted_unique_arms = sorted(
        a for loc in deleted_loci for a in unique_arm_by_locus.get(str(loc["locusId"]), [])
    )
    intact_unique_arms = sorted(
        a for loc in intact_loci for a in unique_arm_by_locus.get(str(loc["locusId"]), [])
    )
    shared_mature_arms: list[str] = []

    retention_by_arm: dict[str, float] = {}
    inferred_share_by_arm: dict[str, float] = {}
    share_bounds_by_arm: dict[str, tuple[float, float]] = {}
    locus_share_basis = "single_locus_or_all_loci_deterministic"

    mode_clean = (locus_share_mode or "auto").strip().lower()
    if mode_clean not in {"auto", "uniform", "sister_arm_proxy"}:
        raise ValueError("locusShareMode must be 'auto', 'uniform', or 'sister_arm_proxy'.")

    statistical_interval_by_arm: dict[str, dict[str, Any] | None] = {}
    sensitivity_grid_by_arm: dict[str, list[float]] = {}
    for arm, del_k in sorted(deleted_counts_per_arm.items()):
        total_k = max(1, int(arm_counts.get(arm, 1)))
        if del_k >= total_k:
            retention_by_arm[arm] = 0.0
            continue

        shared_mature_arms.append(arm)
        arm_encoding_loci = [loc for loc in family_loci if arm in loc["arms"]]
        n_del_enc = sum(1 for loc in arm_encoding_loci if str(loc["locusId"]) in deleted_ids)
        n_int_enc = max(1, len(arm_encoding_loci) - n_del_enc)
        stat_ci: dict[str, Any] | None = None
        extra_conv_endpoints: set[float] = set()
        if locus_share is not None and len(deleted_loci) == 1:
            eff_share = max(0.0, min(1.0, float(locus_share)))
            locus_share_basis = "user_specified"
            lo_s = max(0.01, eff_share - 0.10)
            hi_s = min(0.99, eff_share + 0.10)
        else:
            proxy_share: float | None = None
            if mode_clean in {"auto", "sister_arm_proxy"} and len(arm_encoding_loci) >= 2:
                if all(bool(unique_arm_by_locus.get(str(loc["locusId"]))) for loc in arm_encoding_loci):
                    if parsed_rep_locus_counts is not None and all(
                        str(loc["locusId"]) in parsed_rep_locus_counts for loc in arm_encoding_loci
                    ):
                        n_reps_sa = len(next(iter(parsed_rep_locus_counts.values())))
                        rep_del = [
                            sum(
                                parsed_rep_locus_counts[str(loc["locusId"])][r_i]
                                for loc in arm_encoding_loci
                                if str(loc["locusId"]) in deleted_ids
                            )
                            for r_i in range(n_reps_sa)
                        ]
                        rep_tot = [
                            sum(parsed_rep_locus_counts[str(loc["locusId"])][r_i] for loc in arm_encoding_loci)
                            for r_i in range(n_reps_sa)
                        ]
                        pooled_del = float(sum(rep_del))
                        pooled_tot = float(sum(rep_tot))
                        if pooled_tot >= 10.0:
                            proxy_share, c_lo, c_hi = _wilson_jeffreys_interval_95(
                                pooled_del, pooled_tot, n_del_enc, n_int_enc
                            )
                            rep_props = [
                                (rep_del[r_i] + 0.5 * n_del_enc) / (rep_tot[r_i] + 0.5 * (n_del_enc + n_int_enc))
                                for r_i in range(n_reps_sa)
                                if rep_tot[r_i] > 0
                            ]
                            rep_logits = [math.log(max(1e-6, p) / max(1e-6, 1.0 - p)) for p in rep_props]
                            if len(rep_logits) >= 2:
                                df_rep = len(rep_logits) - 1
                                m_lg = sum(rep_logits) / len(rep_logits)
                                sd_lg = math.sqrt(
                                    sum((x - m_lg) ** 2 for x in rep_logits) / float(df_rep)
                                )
                                se_lg = sd_lg / math.sqrt(len(rep_logits))
                                t_mult = _student_t_crit_975(df_rep)
                                rep_lo = 1.0 / (1.0 + math.exp(-(m_lg - t_mult * se_lg)))
                                rep_hi = 1.0 / (1.0 + math.exp(-(m_lg + t_mult * se_lg)))
                                rep_sd_p = math.sqrt(
                                    sum((p - sum(rep_props) / len(rep_props)) ** 2 for p in rep_props)
                                    / float(df_rep)
                                )
                            else:
                                df_rep = 0
                                t_mult = None
                                rep_lo, rep_hi, rep_sd_p = c_lo, c_hi, 0.0
                            # 3p->5p conversion assumption sensitivity: 4-fold relative processing/stability factor kappa in [0.25, 4.0]
                            conv_lo = (0.25 * proxy_share) / (0.25 * proxy_share + (1.0 - proxy_share))
                            conv_hi = (4.0 * proxy_share) / (4.0 * proxy_share + (1.0 - proxy_share))
                            stat_ci = {
                                "pointEstimate": round(proxy_share, 6),
                                "lower95": round(c_lo, 6),
                                "upper95": round(c_hi, 6),
                                "countInputType": "per_replicate_integer_counts",
                                "replicateCount": n_reps_sa,
                                "effectiveReplicateCount": len(rep_logits),
                                "perReplicateDeletedReads": rep_del,
                                "perReplicateTotalReads": rep_tot,
                                "deletedOppositeArmReads": int(round(pooled_del)),
                                "totalOppositeArmReads": int(round(pooled_tot)),
                                "countSamplingInterval95": {
                                    "lower95": round(c_lo, 6),
                                    "upper95": round(c_hi, 6),
                                    "pooledTrials": int(round(pooled_tot)),
                                    "method": "jeffreys_wilson_binomial_95_on_pooled_integer_reads",
                                },
                                "betweenReplicateVariation": {
                                    "replicateProportions": [round(p, 6) for p in rep_props],
                                    "degreesOfFreedom": df_rep,
                                    "tCritical975": round(t_mult, 6) if t_mult is not None else None,
                                    "sampleSd": round(rep_sd_p, 6),
                                    "minReplicateProportion": round(min(rep_props), 6) if rep_props else None,
                                    "maxReplicateProportion": round(max(rep_props), 6) if rep_props else None,
                                    "lower95": round(rep_lo, 6) if df_rep >= 1 else None,
                                    "upper95": round(rep_hi, 6) if df_rep >= 1 else None,
                                    "logitTInterval95": [round(rep_lo, 6), round(rep_hi, 6)] if df_rep >= 1 else None,
                                },
                                "conversionAssumptionSensitivityRange": {
                                    "relative5pTo3pEfficiencyFactorBounds": [0.25, 4.0],
                                    "implied5pShareBounds": [round(conv_lo, 6), round(conv_hi, 6)],
                                },
                                "method": "replicate_integer_sister_arm_with_separated_uncertainties",
                                "caveat": (
                                    "Separates pooled binomial count sampling error, between-replicate dispersion "
                                    "(two-sided t(0.975, df=n-1) on logit scale), and 3p->5p processing/stability ratio assumption sensitivity."
                                ),
                            }
                    elif raw_base_weights is not None:
                        raw_per_loc: dict[str, float] = {}
                        non_integer_detected = False
                        for loc in arm_encoding_loci:
                            lid = str(loc["locusId"])
                            loc_vals = [max(0.0, float(raw_base_weights.get(ua, 0.0))) for ua in unique_arm_by_locus[lid]]
                            if any(v > 0.0 and abs(v - round(v)) > 1e-5 for v in loc_vals):
                                non_integer_detected = True
                            raw_per_loc[lid] = sum(loc_vals)
                        total_opp_reads = sum(raw_per_loc.values())
                        if total_opp_reads >= 10.0:
                            k_del_opp = sum(
                                raw_per_loc[str(loc["locusId"])]
                                for loc in arm_encoding_loci
                                if str(loc["locusId"]) in deleted_ids
                            )
                            proxy_share, c_lo, c_hi = _wilson_jeffreys_interval_95(
                                k_del_opp, total_opp_reads, n_del_enc, n_int_enc
                            )
                            conv_lo = (0.25 * proxy_share) / (0.25 * proxy_share + (1.0 - proxy_share))
                            conv_hi = (4.0 * proxy_share) / (4.0 * proxy_share + (1.0 - proxy_share))
                            stat_ci = {
                                "pointEstimate": round(proxy_share, 6),
                                "lower95": round(c_lo, 6) if not non_integer_detected else None,
                                "upper95": round(c_hi, 6) if not non_integer_detected else None,
                                "countInputType": (
                                    "pre_averaged_or_normalized_non_integer"
                                    if non_integer_detected
                                    else "single_sample_integer_counts"
                                ),
                                "deletedOppositeArmReads": round(k_del_opp, 2),
                                "totalOppositeArmReads": round(total_opp_reads, 2),
                                "countSamplingInterval95": (
                                    None
                                    if non_integer_detected
                                    else {
                                        "lower95": round(c_lo, 6),
                                        "upper95": round(c_hi, 6),
                                        "pooledTrials": int(round(total_opp_reads)),
                                        "method": "jeffreys_wilson_binomial_95_on_integer_reads",
                                    }
                                ),
                                "betweenReplicateVariation": None,
                                "conversionAssumptionSensitivityRange": {
                                    "relative5pTo3pEfficiencyFactorBounds": [0.25, 4.0],
                                    "implied5pShareBounds": [round(conv_lo, 6), round(conv_hi, 6)],
                                },
                                "method": (
                                    "point_ratio_only_non_integer_input_pass_sisterArmReplicateCounts_for_ci"
                                    if non_integer_detected
                                    else "jeffreys_wilson_binomial_95_on_sister_arm_reads"
                                ),
                                "caveat": (
                                    "Input opposite-arm values are non-integer (pre-averaged/normalized); binomial trial CI is suppressed unless sisterArmReplicateCounts integer counts are supplied."
                                    if non_integer_detected
                                    else "Single-sample integer binomial CI; pass sisterArmReplicateCounts to separate between-replicate variation."
                                ),
                            }
            if proxy_share is not None:
                eff_share = proxy_share
                locus_share_basis = "sister_arm_empirical_proxy"
                conv_lo_eff = (0.25 * eff_share) / (0.25 * eff_share + (1.0 - eff_share))
                conv_hi_eff = (4.0 * eff_share) / (4.0 * eff_share + (1.0 - eff_share))
                lo_s = round(max(0.0001, min(max(0.10, eff_share - 0.25), conv_lo_eff)), 6)
                hi_s = round(min(0.999999, max(min(0.995, eff_share + 0.10), conv_hi_eff)), 6)
                extra_conv_endpoints = {round(conv_lo_eff, 6), round(conv_hi_eff, 6)}
            else:
                eff_share = float(del_k) / float(total_k)
                locus_share_basis = "uniform_unidentifiable_from_mature_seq"
                lo_s = 0.20 if total_k == 2 else max(0.10, round(eff_share * 0.4, 6))
                hi_s = 0.80 if total_k == 2 else min(0.90, round(min(1.0, eff_share * 1.6), 6))

        retention_by_arm[arm] = max(0.0, min(1.0, 1.0 - eff_share))
        inferred_share_by_arm[arm] = round(eff_share, 6)
        share_bounds_by_arm[arm] = (round(lo_s, 6), round(hi_s, 6))
        statistical_interval_by_arm[arm] = stat_ci
        grid_pts = sorted(
            {
                round(lo_s, 6),
                round(lo_s + 0.25 * (hi_s - lo_s), 6),
                round(0.5 * (lo_s + hi_s), 6),
                round(lo_s + 0.75 * (hi_s - lo_s), 6),
                round(hi_s, 6),
                round(eff_share, 6),
                *extra_conv_endpoints,
            }
        )
        sensitivity_grid_by_arm[arm] = grid_pts

    diagnostics = {
        "deletedLoci": [loc["locusId"] for loc in deleted_loci],
        "intactLoci": [loc["locusId"] for loc in intact_loci],
        "sharedMatureArms": shared_mature_arms,
        "deletedUniqueOppositeArms": deleted_unique_arms,
        "intactUniqueOppositeArms": intact_unique_arms,
        "locusShareBasis": locus_share_basis,
        "effectiveDeletedLocusShareByArm": inferred_share_by_arm,
        "statisticalInterval95ByArm": statistical_interval_by_arm,
        "sensitivityShareBoundsByArm": {
            a: {
                "minDeletedShare": b[0],
                "maxDeletedShare": b[1],
                "evaluatedGridShares": sensitivity_grid_by_arm.get(a, [b[0], b[1]]),
                "evaluatedGridPointCount": len(sensitivity_grid_by_arm.get(a, [b[0], b[1]])),
            }
            for a, b in share_bounds_by_arm.items()
        },
        "uncertaintySweepApplicable": bool(shared_mature_arms and locus_share_basis != "user_specified"),
    }
    return retention_by_arm, deleted_loci, family_loci, arm_counts, ambiguous_default_used, diagnostics

def compute_locus_ko_retention_factors(
    conn: sqlite3.Connection,
    canonical_name: str,
    *,
    all_loci: bool = False,
    locus_id: str | None = None,
    locus_share: float | None = None,
    raw_base_weights: dict[str, float] | None = None,
    locus_share_mode: str = "auto",
) -> tuple[dict[str, float], list[dict[str, Any]], list[dict[str, Any]], dict[str, int], bool]:
    """Backward-compatible 5-tuple wrapper over compute_locus_ko_retention_and_diagnostics."""
    ret, del_loci, fam_loci, arm_counts, amb_used, _diag = compute_locus_ko_retention_and_diagnostics(
        conn,
        canonical_name,
        all_loci=all_loci,
        locus_id=locus_id,
        locus_share=locus_share,
        raw_base_weights=raw_base_weights,
        locus_share_mode=locus_share_mode,
    )
    return ret, del_loci, fam_loci, arm_counts, amb_used

def cluster_members_for_mirna(
    conn: sqlite3.Connection,
    canonical_name: str,
) -> tuple[str | None, str | None, list[str], dict[str, float]]:
    """Find the chromosomal polycistronic cluster containing canonical_name and return exact locus retention factors."""
    encoding_loci, _all_loci, _arm_counts = resolve_precursor_loci_for_mirna(conn, canonical_name)
    enc_locus_ids = {str(loc["locusId"]).upper() for loc in encoding_loci}
    exact_stem = mirna_precursor_stem(canonical_name)

    matched_id: str | None = None
    matched_info: dict[str, Any] | None = None
    for cid, info in GENOMIC_MIRNA_CLUSTERS.items():
        cluster_loci = {str(x).upper() for x in (info.get("loci") or [])}
        if exact_stem in info["stems"] or bool(enc_locus_ids & cluster_loci):
            matched_id = cid
            matched_info = info
            break

    if matched_info is None:
        ret_map, _del, _all, _cnts, _amb = compute_locus_ko_retention_factors(conn, canonical_name, all_loci=False)
        return None, None, sorted(ret_map.keys()), ret_map

    retention_map: dict[str, float] = {}
    # 1. Single-locus stems in the cluster (100% deletion on KO)
    for c_stem in matched_info["stems"]:
        rows = conn.execute(
            "SELECT canonical_name FROM mirna_catalog WHERE canonical_name = ? OR canonical_name GLOB ?",
            (c_stem, f"{c_stem}-*"),
        ).fetchall()
        for row in rows:
            cand = str(row[0])
            if mirna_precursor_stem(cand) == c_stem:
                retention_map[cand] = 0.0

    # 2. Multi-locus hairpins residing in this specific chromosomal cluster (never touching other chromosomes!)
    cluster_locus_set = {str(x).upper() for x in (matched_info.get("loci") or [])}
    if cluster_locus_set:
        for _base_key, loci_defs in HUMAN_MULTI_LOCUS_PRECURSORS.items():
            matching_defs = [d for d in loci_defs if str(d["locusId"]).upper() in cluster_locus_set]
            if not matching_defs:
                continue
            arm_totals: Counter[str] = Counter()
            for d in loci_defs:
                for a in d["arms"]:
                    arm_totals[a] += 1
            arm_deleted: Counter[str] = Counter()
            for d in matching_defs:
                for a in d["arms"]:
                    arm_deleted[a] += 1
            for arm, del_k in arm_deleted.items():
                exists = conn.execute(
                    "SELECT 1 FROM mirna_catalog WHERE canonical_name = ?",
                    (arm,),
                ).fetchone()
                if exists is not None or arm == canonical_name:
                    tot_k = max(1, arm_totals[arm])
                    retention_map[arm] = 0.0 if del_k >= tot_k else max(0.0, 1.0 - float(del_k) / float(tot_k))

    if canonical_name not in retention_map:
        retention_map[canonical_name] = 0.0
    return matched_id, str(matched_info["label"]), sorted(retention_map.keys()), retention_map

def compute_paralog_diagnostics(
    base_weights: dict[str, float],
    families: list[str],
    family_members: list[str],
    perturbed_members: list[str],
    variant_weights: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Quantify genetic compensation risk from intact paralogs AND residual duplicate genomic loci in the seed family."""
    perturbed_set = set(perturbed_members)
    family_total = sum(max(0.0, float(base_weights.get(m, 0.0))) for m in family_members)
    if variant_weights is not None:
        residual_entries = [
            {"mirna": m, "weight": round(max(0.0, float(variant_weights.get(m, 0.0))), 4)}
            for m in family_members
            if float(variant_weights.get(m, 0.0)) > 1e-12
            and (m not in perturbed_set or float(variant_weights.get(m, 0.0)) >= 0.08 * max(1e-12, float(base_weights.get(m, 0.0))))
        ]
        residual_sum = sum(max(0.0, float(variant_weights.get(m, 0.0))) for m in family_members)
    else:
        residual_entries = [
            {"mirna": m, "weight": round(float(base_weights.get(m, 0.0)), 4)}
            for m in family_members
            if m not in perturbed_set and float(base_weights.get(m, 0.0)) > 0
        ]
        residual_sum = sum(max(0.0, float(base_weights.get(m, 0.0))) for m in family_members if m not in perturbed_set)

    residual_entries.sort(key=lambda item: (-float(item["weight"]), str(item["mirna"])))
    residual_ratio = min(1.0, max(0.0, residual_sum / family_total)) if family_total > 0 else 0.0
    if residual_ratio >= 0.50:
        risk = "high"
        advice = (
            f"高残存ファミリー重み警告: 同一Seedファミリー ({', '.join(families) or 'N/A'}) の実効AGO2重みプールの "
            f"{residual_ratio * 100:.1f}% が未破壊パラログまたは重複遺伝子座 ({', '.join(x['mirna'] for x in residual_entries[:4])}) に残存しています"
            "（※モデル内の残存ファミリー重み比であり実測表現型回復率そのものではありませんが、単一ローカスKOでは標的脱抑制が緩衝されやすいため、"
            "重複ローカス同時KOまたはLNA-ASO/Tough Decoy一括阻害との比較を推奨します）。"
        )
    elif residual_ratio >= 0.15:
        risk = "moderate"
        advice = (
            f"中程度残存ファミリー重み注意: 同一Seedファミリー残存鎖 ({', '.join(x['mirna'] for x in residual_entries[:4])}) が "
            f"ファミリー実効AGO2重みの {residual_ratio * 100:.1f}% を保持しています。"
        )
    else:
        risk = "low"
        advice = "同一Seedファミリー内の残存パラログ・重複ローカスAGO2重み比は低水準です。"
    return {
        "seedFamilies": families,
        "residualFamilyWeightRatio": round(residual_ratio, 4),
        "paralogCompensationIndex": round(residual_ratio, 4),
        "metricDefinition": "post_perturbation_seed_family_ago2_weight_sum_over_baseline_family_weight_sum",
        "intactSiblingCount": len(residual_entries),
        "intactSiblings": residual_entries[:10],
        "compensationRisk": risk,
        "recommendation": advice,
    }

def classify_mirna_db_coverage(
    conn: sqlite3.Connection,
    canonical_names: list[str],
    expressed_genes: set[str] | None = None,
) -> dict[str, dict[str, Any]]:
    """Distinguish 'DB has no TargetScan predictions for this miRNA' from 'DB targets are unexpressed in sample'."""
    unique_names = sorted({str(m) for m in canonical_names if m})
    if not unique_names:
        return {}
    ph = ",".join("?" for _ in unique_names)
    fam_rows = conn.execute(
        f"SELECT canonical_name, targetscan_family FROM targetscan_family_member WHERE canonical_name IN ({ph}) ORDER BY canonical_name, targetscan_family",
        unique_names,
    ).fetchall()
    mirna_fams: dict[str, list[str]] = {m: [] for m in unique_names}
    all_fams: set[str] = set()
    for r in fam_rows:
        m_name = str(r[0])
        f_name = str(r[1])
        mirna_fams.setdefault(m_name, []).append(f_name)
        all_fams.add(f_name)

    site_bundle = _get_db_binding_site_bundle(conn)
    has_guide_sites = bool(site_bundle.get("has_guide_sites"))
    by_guide = site_bundle.get("by_guide") or {}
    by_guide_gene = site_bundle.get("by_guide_gene") or {}
    by_fam_gene = site_bundle.get("by_family_gene") or {}

    fam_genes: dict[str, set[str]] = {f: set() for f in all_fams}
    if all_fams:
        f_list = sorted(all_fams)
        f_ph = ",".join("?" for _ in f_list)
        p_rows = conn.execute(
            f"SELECT targetscan_family, gene_symbol FROM target_prediction WHERE targetscan_family IN ({f_ph})",
            f_list,
        ).fetchall()
        for pr in p_rows:
            fam_genes.setdefault(str(pr[0]), set()).add(str(pr[1]))

    result: dict[str, dict[str, Any]] = {}
    for m in unique_names:
        fams = mirna_fams.get(m, [])
        guide_only_genes = {str(gr[0]) for gr in by_guide.get(m, ())} if has_guide_sites else set()
        if not fams and not guide_only_genes:
            result[m] = {
                "families": [],
                "db_target_count": 0,
                "expressed_target_count": 0,
                "status": "no_seed_family",
            }
            continue
        union_genes: set[str] = set(guide_only_genes)
        for f in fams:
            for g_cand in fam_genes.get(f, set()):
                if has_guide_sites and (m, g_cand) not in by_guide_gene:
                    fg_rows = by_fam_gene.get((f, g_cand))
                    if fg_rows and all(_is_guide_specific_3prime_compensatory_site(str(fr[4] or "")) for fr in fg_rows):
                        continue
                union_genes.add(g_cand)
        db_cnt = len(union_genes)
        exp_cnt = len(union_genes & expressed_genes) if expressed_genes is not None else db_cnt
        if db_cnt == 0:
            status = "db_unindexed_family"
        elif expressed_genes is not None and exp_cnt == 0:
            status = "predicted_targets_unexpressed"
        else:
            status = "predicted_with_expressed_targets"
        result[m] = {
            "families": fams,
            "db_target_count": db_cnt,
            "expressed_target_count": exp_cnt,
            "status": status,
        }
    return result

_TF_MATRIX_CACHE: dict[tuple[str, str, str, bool], dict[str, Any] | None] = {}
_TF_BASE_CORR_CACHE: dict[tuple[str, int, bool], dict[str, Any] | None] = {}
_TF_MATRIX_LOCK = threading.Lock()

def _load_or_save_tf_base_npz_cache(
    snap_hash: str,
    n_tf_catalog: int,
    *,
    save_payload: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """Persist or reload unmasked sparse TF base correlations (`allow_pickle=False`) across processes (`P2-1`)."""
    if not HAS_NUMPY:
        return None
    from mirage_core.io_sqlite import get_secure_user_cache_dir

    cdir = get_secure_user_cache_dir()
    if cdir is None:
        return None
    short_h = snap_hash.split(":", 1)[-1][:24]
    cfile = cdir / f"mirage_tf_base_v1_{short_h}_ntf{n_tf_catalog}.npz"
    if save_payload is not None:
        if len(save_payload["genes_all"]) < 1000:
            return None
        try:
            g_joined = "\n".join(save_payload["genes_all"]).encode("ascii", errors="replace")
            g_u8 = np.frombuffer(g_joined, dtype=np.uint8)
            tmp_f = cfile.with_name(f"{cfile.stem}.{os.getpid()}.tmp.npz")
            np.savez(
                tmp_f,
                genes_ascii=g_u8,
                tf_indices=np.asarray(save_payload["tf_indices"], dtype=np.int32),
                n_p=np.asarray([int(save_payload["n_p"])], dtype=np.int32),
                nz_r=save_payload["nz_r"],
                nz_c=save_payload["nz_c"],
                nz_v=save_payload["nz_v"],
            )
            os.replace(tmp_f, cfile)
        except Exception:
            pass
        return None
    if not cfile.is_file():
        return None
    try:
        with np.load(cfile, allow_pickle=False) as zf:
            genes_all = bytes(zf["genes_ascii"].tobytes()).decode("ascii").split("\n")
            tf_indices = [int(x) for x in zf["tf_indices"].tolist()]
            n_p = int(zf["n_p"][0])
            nz_r = np.asarray(zf["nz_r"], dtype=np.int32)
            nz_c = np.asarray(zf["nz_c"], dtype=np.int32)
            nz_v = np.asarray(zf["nz_v"], dtype=np.float64)
        g2i = {g: idx for idx, g in enumerate(genes_all)}
        tf_names = [genes_all[idx] for idx in tf_indices]
        return {
            "genes_all": genes_all,
            "g2i": g2i,
            "tf_indices": tf_indices,
            "tf_names": tf_names,
            "n_p": n_p,
            "nz_r": nz_r,
            "nz_c": nz_c,
            "nz_v": nz_v,
        }
    except Exception:
        return None

def row_target_score_tuple(row: sqlite3.Row | dict[str, Any]) -> tuple[float, float, float, int]:
    """Return ascending sort tuple where more negative cumulative multi-site score ranks first."""
    weighted = row["weighted_context_score"]
    context = row["context_score"]
    w_pct = row["weighted_context_score_percentile"]
    c_pct = row["context_score_percentile"]
    site_count = int(row["site_count"] or 1) if "site_count" in row.keys() else 1
    primary = float(weighted) if weighted is not None else (float(context) if context is not None else 0.0)
    secondary = float(context) if context is not None else primary
    pct = float(w_pct) if w_pct is not None else (float(c_pct) if c_pct is not None else 0.0)
    return (primary, secondary, -pct, -site_count)

def candidate_score_tuple(candidate: TargetCandidate) -> tuple[float, float, float, int]:
    weighted = candidate.weighted_context_score
    context = candidate.context_score
    w_pct = candidate.weighted_context_score_percentile
    c_pct = candidate.context_score_percentile
    primary = float(weighted) if weighted is not None else (float(context) if context is not None else 0.0)
    secondary = float(context) if context is not None else primary
    pct = float(w_pct) if w_pct is not None else (float(c_pct) if c_pct is not None else 0.0)
    return (primary, secondary, -pct, -int(candidate.site_count or 1))

def _target_prediction_has_provenance(conn: sqlite3.Connection) -> bool:
    cols = {str(r[1]) for r in conn.execute("PRAGMA table_info(target_prediction)").fetchall()}
    return "representative_transcript_id" in cols

def compute_weighted_cs_from_air(context_score: float, site_air: float) -> float:
    """Compute exact TargetScan site weighted context++ score `WCS = log2(1 + AIR * (2^CS - 1))` using `log1p`/`expm1`."""
    air_clamped = max(0.0, min(1.0, float(site_air)))
    if air_clamped <= 0.0 or context_score >= 0.0:
        return 0.0
    ln2 = math.log(2.0)
    arg = air_clamped * math.expm1(float(context_score) * ln2)
    if arg <= -1.0 + 1e-15:
        return float(context_score)
    return math.log1p(arg) / ln2

def compute_unadjusted_cs_from_wcs_and_air(weighted_context_score: float, site_air: float) -> float:
    """Invert `WCS = log2(1 + AIR * (2^CS - 1))` for `CS` when only `WCS` and `AIR` are present."""
    if weighted_context_score >= 0.0:
        return 0.0
    air_eff = max(0.05, min(1.0, float(site_air)))
    ln2 = math.log(2.0)
    arg = math.expm1(float(weighted_context_score) * ln2) / air_eff
    if arg <= -1.0 + 1e-15:
        return -15.0
    return math.log1p(arg) / ln2

def compute_site_air_from_targetscan_scores(
    context_score: float | None,
    weighted_context_score: float | None,
) -> tuple[float, str, float]:
    """Recover TargetScan site Affected Isoform Ratio via exact `AIR = expm1(WCS*ln2) / expm1(CS*ln2)`."""
    if context_score is None:
        return 1.0, "missing_context_score_default", 1.0
    cs = float(context_score)
    if abs(cs) < 0.005 or cs >= 0.0:
        return 1.0, "unidentifiable_near_zero_cs", 1.0
    if weighted_context_score is None:
        return 1.0, "missing_wcs_default", 0.0
    wcs = float(weighted_context_score)
    ln2 = math.log(2.0)
    denom = math.expm1(cs * ln2)
    if abs(denom) <= 1e-12:
        return 1.0, "unidentifiable_near_zero_cs", 1.0
    raw_air = math.expm1(wcs * ln2) / denom
    clamped = max(0.0, min(1.0, raw_air))
    bounds: list[float] = []
    for d_cs in (-0.0005, 0.0005):
        cs_b = min(-1e-6, cs + d_cs)
        den_b = math.expm1(cs_b * ln2)
        for d_wcs in (-0.0005, 0.0005):
            wcs_b = min(0.0, wcs + d_wcs)
            bounds.append(max(0.0, min(1.0, math.expm1(wcs_b * ln2) / den_b)))
    half_width = 0.5 * (max(bounds) - min(bounds)) if bounds else 0.0
    return round(clamped, 6), "targetscan_expm1_inverted", round(half_width, 6)

def compute_effective_target_score_and_affinity(
    row: sqlite3.Row | dict[str, Any],
    gene_isoform_ratios: dict[str, float] | None,
    *,
    has_prov: bool = True,
) -> tuple[float | None, float, float, bool]:
    """Compute sample-specific (eff_weighted_context_score, eff_positive_affinity, eff_air, ratio_applied).

    Shared identically between Forward MiRAGE (load_candidates) and Reverse MiRAGE so 3'UTR isoform
    usage / proximal APA shortening (u_g = 0) affects target eligibility and weighting consistently
    via TargetScan's exact `WCS = log2(1 + AIR * (2^CS - 1))`.
    """
    gene = str(row["gene_symbol"])
    raw_weighted = float(row["weighted_context_score"]) if row["weighted_context_score"] is not None else None
    raw_context = float(row["context_score"]) if row["context_score"] is not None else None
    row_keys = set(row.keys())
    db_air = (
        float(row["mean_isoform_ratio"] or 1.0)
        if has_prov and "mean_isoform_ratio" in row_keys and row["mean_isoform_ratio"] is not None
        else 1.0
    )
    if gene_isoform_ratios is not None and gene in gene_isoform_ratios:
        u_g = max(0.0, min(1.0, float(gene_isoform_ratios[gene])))
        base_c = (
            raw_context
            if raw_context is not None
            else (
                compute_unadjusted_cs_from_wcs_and_air(raw_weighted, db_air)
                if raw_weighted is not None and has_prov
                else (raw_weighted or 0.0)
            )
        )
        eff_weighted = compute_weighted_cs_from_air(base_c, u_g)
        eff_aff = max(0.0, -float(eff_weighted))
        return eff_weighted, eff_aff, u_g, True

    raw_for_aff = raw_weighted if raw_weighted is not None else (raw_context or 0.0)
    eff_aff = max(0.0, -float(raw_for_aff))
    return raw_weighted, eff_aff, db_air, False

_DB_BINDING_SITE_CACHE: dict[str, dict[str, Any]] = {}
_DB_CONTENT_HASH_CACHE: dict[tuple[Any, ...], str] = {}

_DB_SYNC_LOCK = threading.Lock()

def _read_sqlite_wal_snapshot_token(db_file: str) -> tuple[Any, ...] | None:
    """Read main SQLite header (100B), WAL stat+header (32B), and SHM WalIndexHdr (136B) for WAL-safe cache invalidation."""
    if not db_file:
        return None
    try:
        resolved = Path(db_file).resolve()
        st = resolved.stat()
        with resolved.open("rb") as fh:
            db_hdr = fh.read(100)
        wal_path = Path(str(resolved) + "-wal")
        if wal_path.exists():
            wst = wal_path.stat()
            with wal_path.open("rb") as wfh:
                wal_hdr = wfh.read(32)
            wal_sig: tuple[Any, ...] = (wst.st_size, wst.st_mtime_ns, wal_hdr)
        else:
            wal_sig = (0, 0, b"")
        shm_path = Path(str(resolved) + "-shm")
        if shm_path.exists():
            with shm_path.open("rb") as sfh:
                # Bytes 0..99 hold both 48-byte WalIndexHdr copies plus nBackfill (excluding reader-mutated aReadMark slots)
                shm_hdr = sfh.read(100)
        else:
            shm_hdr = b""
        return (
            str(resolved),
            st.st_size,
            st.st_mtime_ns,
            st.st_ino,
            db_hdr,
            wal_sig,
            shm_hdr,
        )
    except OSError:
        return None

def _canonical_sql_cell_lossless(val: Any) -> str:
    if val is None:
        return "N"
    if isinstance(val, bool):
        return "B:1" if val else "B:0"
    if isinstance(val, int):
        return f"I:{val}"
    if isinstance(val, float):
        if math.isnan(val):
            return "F:nan"
        if math.isinf(val):
            return "F:+inf" if val > 0 else "F:-inf"
        norm_f = 0.0 if val == 0.0 else float(val)
        return f"F:{norm_f.hex()}"
    if isinstance(val, bytes):
        return f"X:{val.hex()}"
    s_val = str(val)
    return f"S:{len(s_val)}:{s_val}"

def compute_reference_db_content_hash_from_conn(conn: sqlite3.Connection) -> str:
    """Compute lossless full 64-hex SHA-256 content digest across all biological reference tables on `conn`'s current snapshot."""
    hasher = hashlib.sha256()
    hasher.update(b"mirage_refdb_v4\n")
    old_rf = conn.row_factory
    conn.row_factory = None
    try:
        tables = {
            str(r[0])
            for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
        }
        ref_tables_in_order = (
            "tissue_catalog",
            "mirna_catalog",
            "mirna_name_map",
            "mirna_legacy_name_map",
            "mirna_sequence_map",
            "targetscan_family_member",
            "target_prediction",
            "target_transcript_prediction",
            "target_physical_site",
            "target_binding_site",
            "target_guide_binding_site",
            "expression_profile",
            "mrna_expression",
        )
        cell_fmt = _canonical_sql_cell_lossless
        upd = hasher.update
        for tbl_name in ref_tables_in_order:
            if tbl_name not in tables:
                upd(f"tbl_absent|{tbl_name}\n".encode("utf-8"))
                continue
            col_info = conn.execute(f"PRAGMA table_info({tbl_name})").fetchall()
            col_names = [str(c[1]) for c in col_info if str(c[1]) != "imported_at"]
            if not col_names:
                continue
            upd(f"tbl_schema|{tbl_name}|{','.join(col_names)}\n".encode("utf-8"))
            quoted_cols = ", ".join(f'"{cname}"' for cname in col_names)
            order_cols = ", ".join(f'"{cname}"' for cname in col_names[: min(6, len(col_names))])
            prefix = f"{tbl_name}|"
            for r in conn.execute(f"SELECT {quoted_cols} FROM {tbl_name} ORDER BY {order_cols}"):
                encoded_cells = "|".join(cell_fmt(cell) for cell in r)
                upd((prefix + encoded_cells + "\n").encode("utf-8"))
    finally:
        conn.row_factory = old_rf
    return f"sha256:{hasher.hexdigest()}"

_GUIDE_SPECIFIC_3PRIME_COMP_SITE_TYPES: frozenset[str] = frozenset(
    {"-2", "-3", "3prime_comp", "3prime_comp_2", "3prime_comp_3", "3'-compensatory", "3p_comp"}
)

_FALLBACK_SITE_TYPE_LN_KD_BASE: dict[str, tuple[float, float]] = {
    "8mer": (-3.00, 3.20),
    "8mer-1a": (-3.00, 3.20),
    "7mer-m8": (-2.20, 2.80),
    "7mer-a1": (-1.65, 2.50),
    "6mer": (-1.05, 2.00),
    "offset_6mer": (-0.65, 1.50),
    "offset-6mer": (-0.65, 1.50),
    "-3": (-2.10, 2.40),
    "-2": (-1.85, 2.20),
    "3prime_comp_3": (-2.10, 2.40),
    "3prime_comp_2": (-1.85, 2.20),
    "3prime_comp": (-1.95, 2.30),
}

def _is_guide_specific_3prime_compensatory_site(site_type: str | None) -> bool:
    """Return True iff `site_type` denotes a paralog-specific 3'-compensatory site (`-2` / `-3`)."""
    if not site_type:
        return False
    st_norm = str(site_type).strip().lower()
    if st_norm in _GUIDE_SPECIFIC_3PRIME_COMP_SITE_TYPES:
        return True
    parts = [p.strip() for p in st_norm.split(";") if p.strip()]
    return bool(parts) and all(p in _GUIDE_SPECIFIC_3PRIME_COMP_SITE_TYPES for p in parts)

def _fallback_ln_kd_from_context_score(site_type: str | None, unadj_cs: float) -> float:
    """Calibrated McGeary-2019 site-type + context fallback `ln K_D` when `predicted_ln_kd` is NULL.

    Replaces the uncalibrated `8.0 * context_score` linear proxy that previously forced missing-Kd and
    3'-compensatory (`-2`/`-3`) rows onto the `ln K_D = -6.5` (`ka_rel = 665.1`) hard ceiling.
    """
    cs_clamped = min(0.0, max(-1.20, float(unadj_cs)))
    st_first = str(site_type or "").split(";", 1)[0].strip().lower()
    base_lnkd, cs_slope = _FALLBACK_SITE_TYPE_LN_KD_BASE.get(st_first, (-1.80, 3.00))
    return max(-5.60, min(-0.50, base_lnkd + cs_slope * cs_clamped))

_CSR_GUIDE_SUPP_IDX_CACHE: dict[tuple[str, str, tuple[str, ...]], Any] = {}
_CSR_GUIDE_SUPP_IDX_LOCK = threading.Lock()

def _resolve_canonical_guide_db_site_records(
    site_bundle: dict[str, Any],
    canonical_name: str,
    families: tuple[str, ...] | list[str],
    *,
    fallback_sites_by_fam: dict[str, list[Any]] | None = None,
    csr_gui_mask: Any = None,
    csr_fam_mask: Any = None,
) -> list[list[Any]]:
    """Return ordered site record lists for `canonical_name` with paralog-isolated 3'-compensatory handling.

    - Preserves `by_guide[canonical_name]` (including `canonical_name`'s own `-2`/`-3` 3'-compensatory sites and
      biochemical `predicted_ln_kd`).
    - Supplements uncovered `(gene, utr_start, utr_end)` coordinates from `by_family[fk]` ONLY for canonical seed
      site types (`not _is_guide_specific_3prime_compensatory_site`), preventing sibling-paralog `-2`/`-3` sites
      (e.g., `hsa-miR-519d-3p` on `CTDSPL`/`RBM24`/`OPCML` or `hsa-miR-424-5p` on `SIX6`) from leaking onto
      non-binding family members (`hsa-miR-17-5p`, `hsa-miR-16-5p`) when `has_guide_sites` is True.
    """
    has_guide_tbl = bool(site_bundle.get("has_guide_sites"))
    by_guide = site_bundle.get("by_guide") or {}
    by_family = site_bundle.get("by_family") or {}
    has_sites = bool(site_bundle.get("has_sites"))
    fb_map = fallback_sites_by_fam or {}
    fams_tup = (families,) if isinstance(families, str) else tuple(families)

    # E1: Zero-tuple C-speed CSR expressed-gene fast path when using `csr_mmap_v1`
    if (
        HAS_NUMPY
        and site_bundle.get("storageBackend") == "csr_mmap_v1"
        and (csr_gui_mask is not None or csr_fam_mask is not None)
        and hasattr(by_guide, "backing")
        and hasattr(by_family, "backing")
    ):
        gui_b = by_guide.backing
        fam_b = by_family.backing
        db_h_csr = str(site_bundle.get("dbContentHash") or "")
        if has_guide_tbl and gui_b is not None and canonical_name in by_guide:
            g_bounds = by_guide.get_owner_bounds(canonical_name)
            assert g_bounds is not None
            lo_g, hi_g = g_bounds
            ck_supp = (db_h_csr, canonical_name, fams_tup)
            supp_idx_arr = _CSR_GUIDE_SUPP_IDX_CACHE.get(ck_supp)
            if supp_idx_arr is None and fam_b is not None:
                with _CSR_GUIDE_SUPP_IDX_LOCK:
                    supp_idx_arr = _CSR_GUIDE_SUPP_IDX_CACHE.get(ck_supp)
                    if supp_idx_arr is None:
                        g_genes_cov = set(gui_b.genes[int(gid)] for gid in gui_b.gene_id_arr[lo_g:hi_g].tolist())
                        g_coords_cov = set(
                            (gui_b.genes[int(gid)], int(us_v), int(ue_v))
                            for gid, us_v, ue_v in zip(
                                gui_b.gene_id_arr[lo_g:hi_g].tolist(),
                                gui_b.us_arr[lo_g:hi_g].tolist(),
                                gui_b.ue_arr[lo_g:hi_g].tolist(),
                            )
                        )
                        supp_idxs_py: list[int] = []
                        st_3p = {
                            sid
                            for sid, st_s in enumerate(fam_b.stypes)
                            if _is_guide_specific_3prime_compensatory_site(st_s)
                        }
                        for fk in fams_tup:
                            f_bounds = by_family.get_owner_bounds(fk)
                            if f_bounds is None:
                                continue
                            lo_f, hi_f = f_bounds
                            f_gids = fam_b.gene_id_arr[lo_f:hi_f].tolist()
                            f_uss = fam_b.us_arr[lo_f:hi_f].tolist()
                            f_ues = fam_b.ue_arr[lo_f:hi_f].tolist()
                            f_sts = fam_b.stype_id_arr[lo_f:hi_f].tolist()
                            f_genes = fam_b.genes
                            for k_f in range(hi_f - lo_f):
                                if f_sts[k_f] in st_3p:
                                    continue
                                f_gn = f_genes[f_gids[k_f]]
                                f_us = f_uss[k_f]
                                f_ue = f_ues[k_f]
                                if f_us > 0 and f_ue > 0:
                                    if (f_gn, f_us, f_ue) not in g_coords_cov:
                                        supp_idxs_py.append(lo_f + k_f)
                                elif f_gn not in g_genes_cov:
                                    supp_idxs_py.append(lo_f + k_f)
                        supp_idx_arr = np.asarray(supp_idxs_py, dtype=np.int32)
                        if len(_CSR_GUIDE_SUPP_IDX_CACHE) >= 4096:
                            _CSR_GUIDE_SUPP_IDX_CACHE.clear()
                        _CSR_GUIDE_SUPP_IDX_CACHE[ck_supp] = supp_idx_arr
            g_expr = gui_b.decode_expressed_slice(lo_g, hi_g, csr_gui_mask)
            f_expr = (
                fam_b.decode_expressed_indices(supp_idx_arr, csr_fam_mask)
                if (fam_b is not None and supp_idx_arr is not None and len(supp_idx_arr) > 0)
                else []
            )
            fb_extra = [
                fr
                for fk in fams_tup
                if not (has_sites and fk in by_family)
                for fr in fb_map.get(fk, ())
                if not _is_guide_specific_3prime_compensatory_site(str(fr[4] or ""))
            ]
            out_fast: list[list[Any]] = []
            if g_expr:
                out_fast.append(g_expr)
            if f_expr:
                out_fast.append(f_expr)
            if fb_extra:
                out_fast.append(fb_extra)
            if not out_fast and (hi_g > lo_g or (supp_idx_arr is not None and len(supp_idx_arr) > 0)):
                # Preserve non-empty outer list so `has_fam_db = bool(src_lists)` distinguishes unexpressed vs unindexed
                return [[]]
            return out_fast

    if has_guide_tbl and canonical_name in by_guide:
        g_rows_m = by_guide[canonical_name]
        src_lists: list[list[Any]] = [g_rows_m]
        guide_cov_coords = {(str(gr[0]), int(gr[2]), int(gr[3])) for gr in g_rows_m}
        guide_cov_genes = {str(gr[0]) for gr in g_rows_m}
        fam_supp_rows: list[Any] = []
        for fk in fams_tup:
            fam_src = by_family[fk] if (has_sites and fk in by_family) else fb_map.get(fk, [])
            for fr in fam_src:
                if _is_guide_specific_3prime_compensatory_site(str(fr[4] or "")):
                    continue
                f_gn, f_us, f_ue = str(fr[0]), int(fr[2]), int(fr[3])
                if f_us > 0 and f_ue > 0:
                    if (f_gn, f_us, f_ue) not in guide_cov_coords:
                        fam_supp_rows.append(fr)
                elif f_gn not in guide_cov_genes:
                    fam_supp_rows.append(fr)
        if fam_supp_rows:
            src_lists.append(fam_supp_rows)
        return src_lists

    out_lists: list[list[Any]] = []
    for fk in fams_tup:
        fam_src = by_family[fk] if (has_sites and fk in by_family) else fb_map.get(fk, [])
        if has_guide_tbl:
            filtered_fam = [fr for fr in fam_src if not _is_guide_specific_3prime_compensatory_site(str(fr[4] or ""))]
            if filtered_fam:
                out_lists.append(filtered_fam)
        elif fam_src:
            out_lists.append(fam_src)
    return out_lists

def _resolve_canonical_guide_gene_db_site_records(
    site_bundle: dict[str, Any],
    canonical_name: str | None,
    families: tuple[str, ...] | list[str],
    gene_symbol: str,
) -> tuple[list[Any], bool]:
    """Return `(resolved_site_records, had_any_raw_db_site_rows)` for `(canonical_name, families, gene_symbol)`."""
    has_guide_tbl = bool(site_bundle.get("has_guide_sites"))
    by_gg = site_bundle.get("by_guide_gene") or {}
    by_fg = site_bundle.get("by_family_gene") or {}
    if isinstance(families, str):
        families = (families,)

    g_recs = list(by_gg.get((canonical_name, gene_symbol), ())) if (has_guide_tbl and canonical_name) else []
    raw_f_recs = [fr for fk in families for fr in by_fg.get((fk, gene_symbol), ())]
    had_raw = bool(g_recs or raw_f_recs)
    if not had_raw:
        return [], False

    if g_recs:
        cov_coords = {(int(gr[2]), int(gr[3])) for gr in g_recs}
        out_recs = list(g_recs)
        for fr in raw_f_recs:
            if has_guide_tbl and _is_guide_specific_3prime_compensatory_site(str(fr[4] or "")):
                continue
            f_us, f_ue = int(fr[2]), int(fr[3])
            if f_us > 0 and f_ue > 0 and (f_us, f_ue) not in cov_coords:
                cov_coords.add((f_us, f_ue))
                out_recs.append(fr)
        return out_recs, True

    if has_guide_tbl:
        return [fr for fr in raw_f_recs if not _is_guide_specific_3prime_compensatory_site(str(fr[4] or ""))], True
    return raw_f_recs, True

def _load_db_binding_site_bundle_uncached(conn: sqlite3.Connection, db_hash: str) -> dict[str, Any]:
    # Compiler-free, zero-pickle CSR `mmap` cache in user-owned `0700` dir for >= 20 MB production DBs (`P0-5`, `P2-4`)
    use_csr_mmap_cache = False
    if db_hash and conn.total_changes == 0 and HAS_NUMPY:
        try:
            for _seq, nm, fp in conn.execute("PRAGMA database_list").fetchall():
                if nm == "main" and fp:
                    db_p = Path(str(fp))
                    if db_p.is_file() and db_p.stat().st_size >= 20 * 1024 * 1024:
                        use_csr_mmap_cache = True
                    break
        except OSError:
            use_csr_mmap_cache = False
    if use_csr_mmap_cache:
        mmap_hit = try_load_csr_mmap_site_bundle(db_hash)
        if mmap_hit is not None:
            return mmap_hit

    old_rf = conn.row_factory
    conn.row_factory = None
    intern = sys.intern
    try:
        tables = {
            str(r[0])
            for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()
        }
        if "target_binding_site" not in tables and "target_guide_binding_site" not in tables:
            return {
                "has_sites": False,
                "has_guide_sites": False,
                "by_family": {},
                "by_family_gene": {},
                "by_gene_family": {},
                "by_guide": {},
                "by_guide_gene": {},
                "by_gene_guide": {},
                "dbContentHash": db_hash,
            }

        by_family: dict[str, list[tuple[str, str, int, int, str, float, float, float, float, float | None]]] = {}
        by_family_gene: dict[
            tuple[str, str], list[tuple[str, str, int, int, str, float, float, float, float, float | None]]
        ] = {}
        by_gene_family: dict[str, list[tuple[str, tuple[Any, ...]]]] = {}
        if "target_binding_site" in tables:
            cur_f = conn.execute(
                """
                SELECT targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
                       site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd
                FROM target_binding_site
                ORDER BY targetscan_family, gene_symbol, utr_start, utr_end
                """
            )
            for r in cur_f:
                fam = intern(str(r[0]))
                gene = intern(str(r[1]))
                tx_id = intern(str(r[2] or ""))
                us = int(r[3] or 0)
                ue = int(r[4] or 0)
                stype = intern(str(r[5] or ""))
                def_air = max(0.0, min(1.0, float(r[8]) if r[8] is not None else 1.0))
                wcs = (
                    float(r[7])
                    if r[7] is not None
                    else (compute_weighted_cs_from_air(float(r[6]), def_air) if r[6] is not None else 0.0)
                )
                unadj_cs = (
                    float(r[6])
                    if r[6] is not None
                    else compute_unadjusted_cs_from_wcs_and_air(wcs, def_air)
                )
                raw_ln_kd = float(r[9]) if r[9] is not None else None
                eff_ln_kd = raw_ln_kd if raw_ln_kd is not None else _fallback_ln_kd_from_context_score(stype, unadj_cs)
                ka_rel = math.exp(min(6.5, max(-3.0, -eff_ln_kd)))
                rec = (gene, tx_id, us, ue, stype, unadj_cs, wcs, def_air, ka_rel, raw_ln_kd)
                by_family.setdefault(fam, []).append(rec)
                by_family_gene.setdefault((fam, gene), []).append(rec)
                by_gene_family.setdefault(gene, []).append((fam, rec))

        by_guide: dict[str, list[tuple[str, str, int, int, str, float, float, float, float, float | None]]] = {}
        by_guide_gene: dict[
            tuple[str, str], list[tuple[str, str, int, int, str, float, float, float, float, float | None]]
        ] = {}
        by_gene_guide: dict[str, list[tuple[str, tuple[Any, ...]]]] = {}
        if "target_guide_binding_site" in tables:
            has_fam_tbl = bool(by_family)
            cur_g = conn.execute(
                """
                SELECT canonical_name, targetscan_family, gene_symbol, transcript_id, utr_start, utr_end,
                       site_type, context_score, weighted_context_score, default_site_air, predicted_ln_kd
                FROM target_guide_binding_site
                ORDER BY canonical_name, gene_symbol, utr_start, utr_end
                """
            )
            for gr in cur_g:
                can_m = intern(str(gr[0]))
                fam_g = intern(str(gr[1] or ""))
                gene = intern(str(gr[2]))
                tx_id = intern(str(gr[3] or ""))
                us = int(gr[4] or 0)
                ue = int(gr[5] or 0)
                stype = intern(str(gr[6] or ""))
                def_air = max(0.0, min(1.0, float(gr[9]) if gr[9] is not None else 1.0))
                wcs = (
                    float(gr[8])
                    if gr[8] is not None
                    else (compute_weighted_cs_from_air(float(gr[7]), def_air) if gr[7] is not None else 0.0)
                )
                unadj_cs = (
                    float(gr[7])
                    if gr[7] is not None
                    else compute_unadjusted_cs_from_wcs_and_air(wcs, def_air)
                )
                raw_ln_kd = float(gr[10]) if gr[10] is not None else None
                eff_ln_kd = raw_ln_kd if raw_ln_kd is not None else _fallback_ln_kd_from_context_score(stype, unadj_cs)
                ka_rel = math.exp(min(6.5, max(-3.0, -eff_ln_kd)))
                rec_g = (gene, tx_id, us, ue, stype, unadj_cs, wcs, def_air, ka_rel, raw_ln_kd)
                by_guide.setdefault(can_m, []).append(rec_g)
                by_guide_gene.setdefault((can_m, gene), []).append(rec_g)
                by_gene_guide.setdefault(gene, []).append((can_m, rec_g))
                if fam_g and not has_fam_tbl and not _is_guide_specific_3prime_compensatory_site(stype):
                    by_family.setdefault(fam_g, []).append(rec_g)
                    by_family_gene.setdefault((fam_g, gene), []).append(rec_g)
                    by_gene_family.setdefault(gene, []).append((fam_g, rec_g))
    finally:
        conn.row_factory = old_rf

    has_any_sites = bool(by_family or by_guide)
    bundle_out = {
        "has_sites": has_any_sites,
        "has_guide_sites": bool(by_guide),
        "by_family": by_family,
        "by_family_gene": by_family_gene,
        "by_gene_family": by_gene_family,
        "by_guide": by_guide,
        "by_guide_gene": by_guide_gene,
        "by_gene_guide": by_gene_guide,
        "dbContentHash": db_hash,
    }
    if use_csr_mmap_cache and has_any_sites:
        mmap_saved = save_and_mmap_csr_site_bundle(db_hash, by_family, by_guide)
        if mmap_saved is not None:
            return mmap_saved
    return bundle_out

_PINNED_CONN_SNAPSHOTS: dict[int, tuple[dict[str, Any], str]] = {}
_COUPLED_SNAP_A_MEM_CACHE: dict[tuple[str, str, str], dict[str, Any]] = {}

def cache_coupled_snap_a_in_memory(
    job_id: str,
    eff_cfg_hash: str,
    db_hash: str,
    snap_a: dict[str, Any] | None,
) -> None:
    if not job_id or not eff_cfg_hash or not db_hash or snap_a is None:
        return
    key = (str(job_id), str(eff_cfg_hash), str(db_hash))
    with _DB_SYNC_LOCK:
        _COUPLED_SNAP_A_MEM_CACHE.pop(key, None)
        _COUPLED_SNAP_A_MEM_CACHE[key] = snap_a
        while len(_COUPLED_SNAP_A_MEM_CACHE) > 16:
            _COUPLED_SNAP_A_MEM_CACHE.pop(next(iter(_COUPLED_SNAP_A_MEM_CACHE)), None)

def get_cached_coupled_snap_a_in_memory(
    job_id: str,
    eff_cfg_hash: str,
    db_hash: str,
) -> dict[str, Any] | None:
    if not job_id or not eff_cfg_hash or not db_hash:
        return None
    with _DB_SYNC_LOCK:
        return _COUPLED_SNAP_A_MEM_CACHE.get((str(job_id), str(eff_cfg_hash), str(db_hash)))

def _get_synchronized_db_bundle_and_hash(conn: sqlite3.Connection) -> tuple[dict[str, Any], str]:
    """Return `(site_bundle, db_content_hash)` acquired from the exact same SQLite read snapshot."""
    with _DB_SYNC_LOCK:
        pinned_entry = _PINNED_CONN_SNAPSHOTS.get(id(conn))
    if pinned_entry is not None:
        return pinned_entry

    db_file = ""
    for _seq, name, fpath in conn.execute("PRAGMA database_list").fetchall():
        if name == "main":
            db_file = str(fpath or "")
            break

    # If in-memory DB or connection already has an active transaction/local writes, respect `conn`'s exact MVCC snapshot
    if not db_file or conn.in_transaction or conn.total_changes > 0:
        if db_file and conn.total_changes == 0:
            fast_h = get_cached_hash_for_clean_readonly_conn(conn, db_file)
            if fast_h is not None:
                with _DB_SYNC_LOCK:
                    fast_b = _DB_BINDING_SITE_CACHE.get(fast_h)
                if fast_b is not None:
                    return fast_b, fast_h
        live_hash = compute_reference_db_content_hash_from_conn(conn)
        if db_file and conn.total_changes == 0:
            record_cached_hash_for_clean_file(db_file, live_hash)
        with _DB_SYNC_LOCK:
            cached_b = _DB_BINDING_SITE_CACHE.get(live_hash)
        if cached_b is not None:
            return cached_b, live_hash
        live_bundle = _load_db_binding_site_bundle_uncached(conn, live_hash)
        with _DB_SYNC_LOCK:
            if len(_DB_BINDING_SITE_CACHE) >= 2:
                _DB_BINDING_SITE_CACHE.clear()
            _DB_BINDING_SITE_CACHE[live_hash] = live_bundle
        return live_bundle, live_hash

    tok_pre = _read_sqlite_wal_snapshot_token(db_file)
    started_tx = False
    try:
        conn.execute("BEGIN DEFERRED")
        started_tx = True
        conn.execute("SELECT COUNT(*) FROM sqlite_master").fetchone()
        tok_post = _read_sqlite_wal_snapshot_token(db_file)
        if tok_pre is not None and tok_pre == tok_post:
            with _DB_SYNC_LOCK:
                cached_hash = _DB_CONTENT_HASH_CACHE.get(tok_post)
                cached_bundle = _DB_BINDING_SITE_CACHE.get(cached_hash) if cached_hash is not None else None
            if cached_hash is not None and cached_bundle is not None:
                return cached_bundle, cached_hash

        # Cold-process C-speed OpenSSL SHA-256 lookup (`~80 ms` vs `39.2 s`) ONLY when `tok_pre == tok_post` and zero WAL frames
        raw_sha_clean: str | None = None
        snap_hash_opt: str | None = None
        if tok_pre is not None and tok_pre == tok_post and tok_post[5][0] == 0:
            raw_sha_clean = compute_clean_sqlite_file_sha256(db_file)
            snap_hash_opt = lookup_persistent_refdb_hash_by_file_sha256(raw_sha_clean)

        snap_hash = snap_hash_opt or compute_reference_db_content_hash_from_conn(conn)
        with _DB_SYNC_LOCK:
            snap_bundle = _DB_BINDING_SITE_CACHE.get(snap_hash)
        if snap_bundle is None:
            snap_bundle = _load_db_binding_site_bundle_uncached(conn, snap_hash)
            with _DB_SYNC_LOCK:
                if len(_DB_BINDING_SITE_CACHE) >= 2:
                    _DB_BINDING_SITE_CACHE.clear()
                _DB_BINDING_SITE_CACHE[snap_hash] = snap_bundle

        tok_end = _read_sqlite_wal_snapshot_token(db_file)
        if tok_pre is not None and tok_pre == tok_post and tok_post == tok_end:
            record_cached_hash_for_clean_file(db_file, snap_hash)
            if raw_sha_clean is not None and snap_hash_opt is None:
                store_persistent_refdb_hash_by_file_sha256(raw_sha_clean, snap_hash)
            with _DB_SYNC_LOCK:
                if len(_DB_CONTENT_HASH_CACHE) >= 32:
                    _DB_CONTENT_HASH_CACHE.clear()
                _DB_CONTENT_HASH_CACHE[tok_post] = snap_hash
        return snap_bundle, snap_hash
    finally:
        if started_tx and conn.in_transaction:
            conn.commit()

@contextlib.contextmanager
def _open_pinned_reference_snapshot(db_path: Path) -> Iterator[tuple[sqlite3.Connection, dict[str, Any], str]]:
    """Open a single SQLite connection with a pinned read-only MVCC/WAL snapshot (`P3-01`).

    Enforces `PRAGMA query_only = ON` (unless `MIRAGE_RECORD_DB_JOB_AUDIT == '1'`) so `reference.sqlite`
    is strictly immutable during analysis runs, keeping `st_mtime_ns` and WAL headers 100% invariant!
    """
    resolved = db_path.resolve()
    db_file = str(resolved)
    conn = sqlite3.connect(resolved, isolation_level=None)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA busy_timeout = 5000")
    allow_db_audit_write = os.environ.get("MIRAGE_RECORD_DB_JOB_AUDIT") == "1"
    if not allow_db_audit_write:
        conn.execute("PRAGMA query_only = ON")
    conn_id = id(conn)
    try:
        conn.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchone()
        tok_pre = _read_sqlite_wal_snapshot_token(db_file)
        conn.execute("BEGIN DEFERRED")
        conn.execute("SELECT COUNT(*) FROM sqlite_master").fetchone()
        tok_post = _read_sqlite_wal_snapshot_token(db_file)

        snap_bundle: dict[str, Any] | None = None
        snap_hash: str | None = None
        if tok_pre is not None and tok_pre == tok_post:
            with _DB_SYNC_LOCK:
                cached_h = _DB_CONTENT_HASH_CACHE.get(tok_post)
                cached_b = _DB_BINDING_SITE_CACHE.get(cached_h) if cached_h is not None else None
            if cached_h is not None and cached_b is not None:
                snap_hash = cached_h
                snap_bundle = cached_b

        if snap_hash is None or snap_bundle is None:
            raw_sha_clean: str | None = None
            if tok_pre is not None and tok_pre == tok_post and tok_post[5][0] == 0:
                raw_sha_clean = compute_clean_sqlite_file_sha256(db_file)
                snap_hash = lookup_persistent_refdb_hash_by_file_sha256(raw_sha_clean)
            if snap_hash is None:
                snap_hash = compute_reference_db_content_hash_from_conn(conn)
            with _DB_SYNC_LOCK:
                snap_bundle = _DB_BINDING_SITE_CACHE.get(snap_hash)
            if snap_bundle is None:
                snap_bundle = _load_db_binding_site_bundle_uncached(conn, snap_hash)
                with _DB_SYNC_LOCK:
                    if len(_DB_BINDING_SITE_CACHE) >= 2:
                        _DB_BINDING_SITE_CACHE.clear()
                    _DB_BINDING_SITE_CACHE[snap_hash] = snap_bundle
            tok_end = _read_sqlite_wal_snapshot_token(db_file)
            if tok_pre is not None and tok_pre == tok_post and tok_post == tok_end:
                record_cached_hash_for_clean_file(db_file, snap_hash)
                if raw_sha_clean is not None:
                    store_persistent_refdb_hash_by_file_sha256(raw_sha_clean, snap_hash)
                with _DB_SYNC_LOCK:
                    if len(_DB_CONTENT_HASH_CACHE) >= 32:
                        _DB_CONTENT_HASH_CACHE.clear()
                    _DB_CONTENT_HASH_CACHE[tok_post] = snap_hash

        with _DB_SYNC_LOCK:
            _PINNED_CONN_SNAPSHOTS[conn_id] = (snap_bundle, snap_hash)
        yield conn, snap_bundle, snap_hash
    finally:
        with _DB_SYNC_LOCK:
            _PINNED_CONN_SNAPSHOTS.pop(conn_id, None)
        try:
            if conn.in_transaction:
                conn.execute("COMMIT")
        finally:
            conn.close()

def _get_db_binding_site_bundle(conn: sqlite3.Connection) -> dict[str, Any]:
    """Load and cache target_binding_site records synchronized by content hash within a single read snapshot."""
    bundle, _db_hash = _get_synchronized_db_bundle_and_hash(conn)
    return bundle

def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    prefixes = CSV_FORMULA_PREFIXES
    f_tuple = tuple(fieldnames)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(f_tuple)
        if rows:
            writer.writerows(
                [
                    (f"'{v}" if (isinstance(v, str) and v.startswith(prefixes)) else ("" if v is None else v))
                    for fn in f_tuple
                    for v in (row.get(fn),)
                ]
                for row in rows
            )

def safe_slug(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    return slug.strip("_")[:80] or "item"

def expression_map(rows: list[dict[str, Any]], column: str = "matched_state_tpm") -> dict[str, float]:
    return {str(row["Gene_Symbol"]): float(row[column]) for row in rows}

def parse_continuous_survival_formula(
    value: Any,
    default: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
) -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_CONTINUOUS_SURVIVAL_FORMULAS:
        raise ValueError(
            f"continuousSurvivalFormula must be one of {sorted(VALID_CONTINUOUS_SURVIVAL_FORMULAS)}."
        )
    return norm

def parse_post_binding_efficacy_mode(
    value: Any,
    default: str = DEFAULT_POST_BINDING_EFFICACY_MODE,
) -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_POST_BINDING_EFFICACY_MODES:
        raise ValueError(
            f"postBindingEfficacyMode must be one of {sorted(VALID_POST_BINDING_EFFICACY_MODES)}."
        )
    return norm

def parse_masked_target_mirnas(conn: sqlite3.Connection, raw_masked: Any) -> set[str] | None:
    if raw_masked in (None, "", False, [], ()):
        return None
    items: list[str] = []
    if isinstance(raw_masked, str):
        items = [tok.strip() for tok in re.split(r"[,;\s]+", raw_masked) if tok.strip()]
    elif isinstance(raw_masked, (list, tuple, set, frozenset)):
        items = [str(tok).strip() for tok in raw_masked if str(tok).strip()]
    else:
        raise ValueError("maskedTargetMirnas must be a list/set of miRNA IDs or a comma-separated string.")
    if not items:
        return None
    return {canonical_from_payload(conn, tok) for tok in items}

def parse_close_site_interaction_mode(
    value: Any,
    default: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
) -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_CLOSE_SITE_INTERACTION_MODES:
        raise ValueError(
            f"closeSiteInteractionMode must be one of {sorted(VALID_CLOSE_SITE_INTERACTION_MODES)}."
        )
    return norm

def parse_background_sink_mode(
    value: Any,
    default: str = DEFAULT_BACKGROUND_SINK_MODE,
) -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_BACKGROUND_SINK_MODES:
        raise ValueError(
            f"unindexedGuideBackgroundSinkMode must be one of {sorted(VALID_BACKGROUND_SINK_MODES)}."
        )
    return norm

def parse_counterfactual_equilibrium_mode(
    value: Any,
    default: str = DEFAULT_COUNTERFACTUAL_EQUILIBRIUM_MODE,
) -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_COUNTERFACTUAL_EQUILIBRIUM_MODES:
        raise ValueError(
            f"counterfactualEquilibriumMode must be one of {sorted(VALID_COUNTERFACTUAL_EQUILIBRIUM_MODES)}."
        )
    return norm

def parse_matching_mode(value: Any, default: str = "stable_da") -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_MATCHING_MODES:
        raise ValueError(
            "matchingMode must be 'stable_da', 'continuous_langmuir', 'loading_competition_only', "
            "'target_depletion_only', 'no_competition', or 'greedy'."
        )
    return norm

def parse_gene_isoform_ratios(raw_iso_ratios: Any) -> dict[str, float] | None:
    if raw_iso_ratios is None:
        return None
    if isinstance(raw_iso_ratios, str):
        s_iso = raw_iso_ratios.strip()
        if not s_iso:
            return None
        if s_iso.startswith("{"):
            raw_iso_ratios = json.loads(s_iso)
        else:
            iso_tmp: dict[str, float] = {}
            d_iso = sniff_dialect(s_iso)
            r_iso = [r for r in csv.reader(io.StringIO(s_iso), d_iso) if any(c.strip() for c in r)]
            st_i = 1 if r_iso and parse_float(r_iso[0][-1]) is None else 0
            for r_row in r_iso[st_i:]:
                if len(r_row) >= 2:
                    gk_i = normalize_gene_symbol(r_row[0])
                    gv_i = parse_float(r_row[1])
                    if gk_i and gv_i is not None:
                        iso_tmp[gk_i] = gv_i
            raw_iso_ratios = iso_tmp
    if not isinstance(raw_iso_ratios, dict) or not raw_iso_ratios:
        return None
    out: dict[str, float] = {}
    for gk, gv in raw_iso_ratios.items():
        gnorm = normalize_gene_symbol(str(gk))
        if not gnorm:
            continue
        rval = float(gv)
        if not math.isfinite(rval) or not (0.0 <= rval <= 1.0):
            raise ValueError(f"geneIsoformRatios[{gk!r}] must be in [0.0, 1.0].")
        out[gnorm] = rval
    return out if out else None

def parse_coupled_kinetic_calibration_mode(
    value: Any,
    default: str = DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
) -> str:
    if value is None or str(value).strip() == "":
        return default
    norm = str(value).strip().lower()
    if norm not in VALID_COUPLED_KINETIC_CALIBRATION_MODES:
        raise ValueError(
            f"coupledKineticCalibrationMode must be one of {sorted(VALID_COUPLED_KINETIC_CALIBRATION_MODES)}."
        )
    return norm

def _parse_masked_site_keys(raw_val: Any) -> set[tuple[Any, ...]] | None:
    """Parse optional site-level knockout keys `(mirna_or_star, gene_symbol, utr_start, utr_end[, transcript_selector])`."""
    if raw_val in (None, "", [], (), {}):
        return None
    val_obj = raw_val
    if isinstance(val_obj, str):
        s_raw = val_obj.strip()
        if not s_raw:
            return None
        if s_raw.startswith("["):
            val_obj = json.loads(s_raw)
        else:
            val_obj = [tok.strip() for tok in re.split(r"[;,]+", s_raw) if tok.strip()]
    out_keys: set[tuple[Any, ...]] = set()
    if isinstance(val_obj, (list, tuple, set)):
        for item in val_obj:
            if isinstance(item, (list, tuple)) and len(item) >= 4:
                m_k = str(item[0] or "*").strip() or "*"
                g_k = normalize_gene_symbol(str(item[1] or ""))
                us_k, ue_k = int(item[2]), int(item[3])
                raw_tx_k = str(item[4] or "").strip() if len(item) >= 5 else ""
                tx_k = _normalize_site_override_tx_selector(raw_tx_k) if raw_tx_k and raw_tx_k != "*" else "*"
                if g_k:
                    out_keys.add((m_k, g_k, us_k, ue_k) if tx_k == "*" else (m_k, g_k, us_k, ue_k, tx_k))
            elif isinstance(item, dict):
                m_k = str(item.get("mirna") or item.get("guide") or item.get("canonicalName") or "*").strip() or "*"
                g_k = normalize_gene_symbol(str(item.get("gene") or item.get("geneSymbol") or item.get("targetGene") or ""))
                us_k = int(item.get("utrStart") if item.get("utrStart") is not None else item["start"])
                ue_k = int(item.get("utrEnd") if item.get("utrEnd") is not None else item["end"])
                raw_tx_k = str(item.get("transcriptId") or item.get("sequenceClassId") or item.get("utrSequenceSha256") or "").strip()
                tx_k = _normalize_site_override_tx_selector(raw_tx_k) if raw_tx_k and raw_tx_k != "*" else "*"
                if g_k:
                    out_keys.add((m_k, g_k, us_k, ue_k) if tx_k == "*" else (m_k, g_k, us_k, ue_k, tx_k))
            elif isinstance(item, str) and ":" in item and "-" in item:
                parts_c = item.split(":")
                tx_k = "*"
                if len(parts_c) >= 4:
                    m_k = parts_c[0].strip() or "*"
                    g_k = normalize_gene_symbol(parts_c[1])
                    if re.fullmatch(r"\d+-\d+", parts_c[2].strip()):
                        s_rng = parts_c[2].strip()
                        raw_tx_k = parts_c[3].strip()
                    else:
                        raw_tx_k = parts_c[2].strip()
                        s_rng = parts_c[3].strip()
                    tx_k = _normalize_site_override_tx_selector(raw_tx_k) if raw_tx_k and raw_tx_k != "*" else "*"
                elif len(parts_c) == 3:
                    m_k = parts_c[0].strip() or "*"
                    g_k = normalize_gene_symbol(parts_c[1])
                    s_rng = parts_c[2].strip()
                elif len(parts_c) == 2:
                    m_k = "*"
                    g_k = normalize_gene_symbol(parts_c[0])
                    s_rng = parts_c[1].strip()
                else:
                    continue
                s_pts = s_rng.split("-", 1)
                if g_k and len(s_pts) == 2:
                    us_k, ue_k = int(s_pts[0]), int(s_pts[1])
                    out_keys.add((m_k, g_k, us_k, ue_k) if tx_k == "*" else (m_k, g_k, us_k, ue_k, tx_k))
    return out_keys or None

def _is_site_masked(
    masked_site_keys: set[tuple[Any, ...]] | None,
    mirna_name: str,
    gene_symbol: str,
    us: int,
    ue: int,
    *,
    tx_cls: str = "",
    tx_aliases: tuple[str, ...] | list[str] | None = None,
) -> bool:
    if not masked_site_keys:
        return False
    u_s, u_e = int(us), int(ue)
    if (mirna_name, gene_symbol, u_s, u_e) in masked_site_keys or ("*", gene_symbol, u_s, u_e) in masked_site_keys:
        return True
    tx_tokens: list[str] = []
    for rt in ([tx_cls] + list(tx_aliases or [])):
        ts = str(rt or "").strip()
        if ts and ts != "*" and ts not in tx_tokens:
            tx_tokens.append(ts)
            ts_norm = _normalize_site_override_tx_selector(ts)
            if ts_norm and ts_norm != "*" and ts_norm not in tx_tokens:
                tx_tokens.append(ts_norm)
    for tk in tx_tokens:
        if (mirna_name, gene_symbol, u_s, u_e, tk) in masked_site_keys or ("*", gene_symbol, u_s, u_e, tk) in masked_site_keys:
            return True
    return False

def _serialize_masked_site_keys(keys: set[tuple[Any, ...]] | None) -> list[list[Any]]:
    if not keys:
        return []
    out_s: list[list[Any]] = []
    for kt in sorted(keys, key=lambda t: (str(t[0]), str(t[1]), int(t[2]), int(t[3]), str(t[4]) if len(t) >= 5 else "")):
        if len(kt) >= 5 and str(kt[4]).strip() and str(kt[4]).strip() != "*":
            out_s.append([str(kt[0]), str(kt[1]), int(kt[2]), int(kt[3]), str(kt[4])])
        else:
            out_s.append([str(kt[0]), str(kt[1]), int(kt[2]), int(kt[3])])
    return out_s

def parse_amplitude_calibration_mode(raw: object) -> str:
    if raw in (None, ""):
        return DEFAULT_AMPLITUDE_CALIBRATION_MODE
    s = str(raw).strip().lower()
    if s in {"none", "off", "uncalibrated", "mechanistic_raw", "raw_biophysical"}:
        return "raw_biophysical"
    if s in VALID_AMPLITUDE_CALIBRATION_MODES:
        return s
    raise ValueError(f"amplitudeCalibrationMode must be one of {sorted(VALID_AMPLITUDE_CALIBRATION_MODES)}.")

def parse_cds_decoy_demand_fraction(raw: object, default: float = 0.0) -> float:
    if raw in (None, ""):
        return max(0.0, float(default))
    v = float(raw)
    if not math.isfinite(v) or not (0.0 <= v <= 2.0):
        raise ValueError("cdsDecoyDemandFraction must be a finite number in [0.0, 2.0].")
    return v

def parse_nonconserved_seed_sponge_fraction(raw: object, default: float = 0.0) -> float:
    if raw in (None, ""):
        return max(0.0, float(default))
    v = float(raw)
    if not math.isfinite(v) or not (0.0 <= v <= 2.0):
        raise ValueError("nonconservedSeedSpongeFraction must be a finite number in [0.0, 2.0].")
    return v

def parse_apo_ago2_turnover_ratio(raw: object, default: float = DEFAULT_APO_AGO2_TURNOVER_RATIO) -> float:
    if raw in (None, ""):
        return max(1.0, float(default))
    v = float(raw)
    if not math.isfinite(v) or not (1.0 <= v <= 50.0):
        raise ValueError("apoAgo2TurnoverRatio must be a finite number in [1.0, 50.0].")
    return v

def parse_calibration_gain(raw: object, default: float, field_name: str = "calibrationGain") -> float:
    if raw in (None, ""):
        return float(default)
    v = float(raw)
    if not math.isfinite(v) or not (0.1 <= v <= 10.0):
        raise ValueError(f"{field_name} must be a finite number in [0.1, 10.0].")
    return v

def parse_cds_sponge_overlap_mode(raw: object, default: str = "non_overlapping_r07") -> str:
    if raw in (None, ""):
        return str(default)
    s = str(raw).strip().lower()
    if s not in VALID_CDS_SPONGE_OVERLAP_MODES:
        raise ValueError(f"cdsSpongeOverlapMode must be one of {sorted(VALID_CDS_SPONGE_OVERLAP_MODES)}.")
    return "additive_legacy" if s.startswith("additive_legacy") else s

def resolve_continuous_physics_config(
    matching_mode: str | None = None,
    *,
    compete: bool | None = None,
    loading_competition: bool | None = None,
    target_depletion: bool | None = None,
    site_overlap_mode: str | None = None,
    continuous_survival_formula: Any = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    close_site_interaction_mode: Any = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    steric_exclusion_gap_nt: int | None = None,
) -> dict[str, Any]:
    """Single authoritative physics switch resolver shared by solver, attribution, CLI, and benchmark evaluation."""
    continuous_mode_map = {
        "continuous_langmuir": (True, True),
        "loading_competition_only": (True, False),
        "target_depletion_only": (False, True),
        "no_competition": (False, False),
    }
    mm_norm = str(matching_mode).strip().lower() if matching_mode else ""
    if mm_norm in continuous_mode_map and loading_competition is None and target_depletion is None and compete is None:
        use_loading_comp, use_target_dep = continuous_mode_map[mm_norm]
    elif compete is not None:
        use_loading_comp = bool(compete) if loading_competition is None else bool(loading_competition)
        use_target_dep = bool(compete) if target_depletion is None else bool(target_depletion)
    else:
        use_loading_comp = True if loading_competition is None else bool(loading_competition)
        use_target_dep = True if target_depletion is None else bool(target_depletion)

    if mm_norm in continuous_mode_map:
        mode_name = mm_norm
    elif matching_mode and str(matching_mode).strip():
        mode_name = str(matching_mode).strip()
    elif use_loading_comp and use_target_dep:
        mode_name = "continuous_langmuir"
    elif use_loading_comp and not use_target_dep:
        mode_name = "loading_competition_only"
    elif (not use_loading_comp) and use_target_dep:
        mode_name = "target_depletion_only"
    else:
        mode_name = "no_competition"

    eff_survival_formula = parse_continuous_survival_formula(continuous_survival_formula)
    eff_close_site_mode = parse_close_site_interaction_mode(close_site_interaction_mode)
    if steric_exclusion_gap_nt is not None and str(steric_exclusion_gap_nt).strip() != "":
        eff_steric_gap_nt = max(0, int(steric_exclusion_gap_nt))
    elif eff_close_site_mode == "boltzmann_cooperative_13nt":
        eff_steric_gap_nt = DEFAULT_COOP_STERIC_CLASH_NT
    elif eff_close_site_mode == "ago2_footprint_steric":
        eff_steric_gap_nt = 8
    elif eff_close_site_mode in {"proximate_cooperative", "boltzmann_cooperative"}:
        eff_steric_gap_nt = 6
    else:
        eff_steric_gap_nt = 0

    if site_overlap_mode is None or str(site_overlap_mode).strip() == "":
        eff_overlap_mode = (
            "competitive"
            if (
                use_loading_comp
                or use_target_dep
                or eff_steric_gap_nt > 0
                or eff_close_site_mode in {"ago2_footprint_steric", "proximate_cooperative", "boltzmann_cooperative", "boltzmann_cooperative_13nt"}
            )
            else "independent"
        )
    else:
        eff_overlap_mode = str(site_overlap_mode).strip().lower()
        if eff_overlap_mode not in VALID_SITE_OVERLAP_MODES:
            raise ValueError(f"siteOverlapMode must be one of {sorted(VALID_SITE_OVERLAP_MODES)}.")

    return {
        "mode_name": mode_name,
        "loading_competition": use_loading_comp,
        "target_depletion": use_target_dep,
        "site_overlap_mode": eff_overlap_mode,
        "continuous_survival_formula": eff_survival_formula,
        "close_site_interaction_mode": eff_close_site_mode,
        "steric_exclusion_gap_nt": eff_steric_gap_nt,
    }

def _eval_interval_dp_lnz_only(pred_idx: list[int], z_vals: list[float]) -> float:
    """Return `ln Z` for a 1D non-overlapping interval component in O(m) log-space without overflow."""
    m = len(z_vals)
    if m == 0:
        return 0.0
    if m == 1:
        z0 = max(0.0, z_vals[0])
        return math.log1p(z0) if z0 < 1e8 else (math.log(z0) + 1.0 / z0)
    if all(p == 0 for p in pred_idx):
        l_tot = 0.0
        for zv in z_vals:
            if zv > 0.0:
                l_tot = _logaddexp_pair(l_tot, math.log(zv))
        return l_tot
    l_part = [0.0] * (m + 1)
    for r in range(1, m + 1):
        zr = z_vals[r - 1]
        if zr <= 0.0:
            l_part[r] = l_part[r - 1]
        else:
            l_part[r] = _logaddexp_pair(l_part[r - 1], math.log(zr) + l_part[pred_idx[r - 1]])
    return l_part[m]

def _eval_interval_dp_lnz_and_occupancies(
    pred_idx: list[int],
    z_vals: list[float],
) -> tuple[float, list[float]]:
    """Return `(ln Z, thetas)` in O(m) log-domain probability propagation without O(m^2) covariance pass."""
    m = len(z_vals)
    if m == 0:
        return 0.0, []
    if m == 1:
        z0 = max(0.0, z_vals[0])
        dn = 1.0 + z0
        ln_z = math.log1p(z0) if z0 < 1e8 else (math.log(z0) + 1.0 / z0)
        return ln_z, [z0 / dn]
    if all(p == 0 for p in pred_idx):
        max_zv = max(z_vals)
        if max_zv <= 0.0:
            return 0.0, [0.0] * m
        if max_zv < 1e100:
            s_pos = [zv if zv > 0.0 else 0.0 for zv in z_vals]
            z_sum = math.fsum(s_pos)
            inv_d = 1.0 / (1.0 + z_sum)
            return math.log1p(z_sum), [zv * inv_d for zv in s_pos]
        l_tot = 0.0
        for zv in z_vals:
            if zv > 0.0:
                l_tot = _logaddexp_pair(l_tot, math.log(zv))
        return l_tot, [math.exp(math.log(zv) - l_tot) if zv > 0.0 else 0.0 for zv in z_vals]
    l_part = [0.0] * (m + 1)
    q_prob = [1.0] * (m + 1)
    p_prob = [0.0] * (m + 1)
    for r in range(1, m + 1):
        zr = z_vals[r - 1]
        pr = pred_idx[r - 1]
        if zr <= 0.0:
            l_part[r] = l_part[r - 1]
        else:
            a_l = l_part[r - 1]
            b_l = math.log(zr) + l_part[pr]
            lr = _logaddexp_pair(a_l, b_l)
            l_part[r] = lr
            q_prob[r] = math.exp(a_l - lr)
            p_prob[r] = math.exp(b_l - lr)
    w_state = [0.0] * (m + 1)
    w_state[m] = 1.0
    thetas = [0.0] * m
    for r in range(m, 0, -1):
        wr = w_state[r]
        pr = pred_idx[r - 1]
        th_r = wr * p_prob[r]
        thetas[r - 1] = th_r
        w_state[r - 1] += wr * q_prob[r]
        w_state[pr] += th_r
    return l_part[m], thetas

VALID_REVERSE_ESTIMAND_MODES = {"donor_population_mean", "treated_biosample_mean"}

def parse_reverse_estimand_mode(
    value: Any,
    *,
    has_donors: bool = False,
) -> str:
    """Resolve Reverse MiRAGE target estimand (`donor_population_mean` vs `treated_biosample_mean`)."""
    if value is None or str(value).strip().lower() in {"", "auto"}:
        return "donor_population_mean" if has_donors else "treated_biosample_mean"
    norm = str(value).strip().lower()
    if norm not in VALID_REVERSE_ESTIMAND_MODES:
        raise ValueError(f"estimandMode must be one of {sorted(VALID_REVERSE_ESTIMAND_MODES)} or 'auto'.")
    return norm

from mirage_core.isoform_bounds import (
    _build_component_isoform_subpopulations,
    _build_dispersed_gene_subpopulations,
    _build_subpop_pred_idx,
    _compute_component_frechet_width,
    _eval_fractional_clique_box_bounds,
    _eval_subpop_survival_and_thetas_from_activities,
    _eval_subpop_survival_interval_from_activity_box,
    _evaluate_1d_coupled_2site_isoform_bounds,
    _evaluate_1d_coupled_kinetic_2site_krawczyk_bounds,
    _index_serialized_cf_entries,
    _interval_mul_pair,
    _invert_small_dense_matrix,
    _refine_isoform_bounds_via_woodbury_snap,
    _solve_dense_linear_system_pivoted,
    _solve_general_linear_system,
    _solve_lp_equalities_nonneg_simplex,
    evaluate_gene_counterfactual_channels,
    evaluate_shared_isoform_lfc_bounds,
    evaluate_tandem_apa_threshold_sweep_bounds,
)

def state_file(results_root: Path, job_id: str) -> Path:
    validate_job_id(job_id)
    return results_root / job_id / "analysis_state.json"

_RECENT_ANALYSIS_STATE_MEM_CACHE: dict[str, tuple[int, int, dict[str, Any]]] = {}

def load_analysis_state(results_root: Path, job_id: str) -> dict[str, Any]:
    path = state_file(results_root, job_id)
    if not path.exists():
        raise ValueError("Base analysis state was not found. Run the basic analysis first.")
    try:
        st = path.stat()
        sig = (int(st.st_mtime_ns), int(st.st_size))
    except OSError:
        sig = None
    cache_key = str(path.resolve())
    if sig is not None:
        with _DB_SYNC_LOCK:
            hit = _RECENT_ANALYSIS_STATE_MEM_CACHE.get(cache_key)
        if hit is not None and (hit[0], hit[1]) == sig:
            return hit[2]
    loaded = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(loaded, dict) and "_counterfactualGeneSitesDataA_zlib_b64" in loaded:
        raw_zb64 = loaded.pop("_counterfactualGeneSitesDataA_zlib_b64", None)
        if isinstance(raw_zb64, str) and raw_zb64:
            loaded["counterfactualGeneSitesDataA"] = json.loads(
                zlib.decompress(base64.b64decode(raw_zb64)).decode("utf-8")
            )
    if sig is not None and isinstance(loaded, dict):
        _normalize_state_numeric_maps_inplace(loaded)
        with _DB_SYNC_LOCK:
            if len(_RECENT_ANALYSIS_STATE_MEM_CACHE) >= 8:
                _RECENT_ANALYSIS_STATE_MEM_CACHE.pop(next(iter(_RECENT_ANALYSIS_STATE_MEM_CACHE)), None)
            _RECENT_ANALYSIS_STATE_MEM_CACHE[cache_key] = (sig[0], sig[1], loaded)
    elif isinstance(loaded, dict):
        _normalize_state_numeric_maps_inplace(loaded)
    return loaded

def _normalize_state_numeric_maps_inplace(state: dict[str, Any]) -> None:
    """Normalize immutable numeric baseline maps in `state` ONCE so downstream Step-2 calls share zero-copy references (`P2-4`)."""
    if state.get("_typedMapsNormalized"):
        return
    for float_k in ("baselineTpm", "correctionR", "dataA", "repressionSumsDataA", "boundAgo2DataA", "survivalFactorDataA", "mirnaWeights", "rawMirnaWeights"):
        raw_d = state.get(float_k)
        if isinstance(raw_d, dict):
            state[float_k] = {str(k): float(v) for k, v in raw_d.items()}
    for int_k in ("matchedCountsDataA", "activeCountsByMirnaDataA"):
        raw_i = state.get(int_k)
        if isinstance(raw_i, dict):
            state[int_k] = {str(k): int(v) for k, v in raw_i.items()}
    for nested_k in ("repressionByGeneMirnaDataA", "boundAgo2ByGeneMirnaDataA"):
        raw_n = state.get(nested_k)
        if isinstance(raw_n, dict):
            state[nested_k] = {
                str(g): {str(m): float(val) for m, val in mdict.items()}
                for g, mdict in raw_n.items()
                if isinstance(mdict, dict)
            }
    state["_typedMapsNormalized"] = True

def write_analysis_state(results_root: Path, job_id: str, state: dict[str, Any]) -> None:
    path = state_file(results_root, job_id)
    path.parent.mkdir(parents=True, exist_ok=True)
    # Prune exact zero inner dict entries & compress large counterfactual site records (`E5`: ~90% smaller `analysis_state.json`)
    compact_state = dict(state)
    for sparse_nested_k in ("repressionByGeneMirnaDataA", "boundAgo2ByGeneMirnaDataA"):
        raw_nested = compact_state.get(sparse_nested_k)
        if isinstance(raw_nested, dict):
            compact_state[sparse_nested_k] = {
                gk: {mk: mv for mk, mv in mdict.items() if float(mv) != 0.0}
                for gk, mdict in raw_nested.items()
                if isinstance(mdict, dict) and any(float(mv) != 0.0 for mv in mdict.values())
            }
    mem_state = dict(compact_state)
    _normalize_state_numeric_maps_inplace(mem_state)
    disk_state = dict(compact_state)
    disk_state.pop("_typedMapsNormalized", None)
    cf_sites_raw = disk_state.get("counterfactualGeneSitesDataA")
    if isinstance(cf_sites_raw, dict) and len(cf_sites_raw) >= 200:
        cf_json_bytes = json.dumps(cf_sites_raw, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
        disk_state.pop("counterfactualGeneSitesDataA", None)
        disk_state["_counterfactualGeneSitesDataA_zlib_b64"] = base64.b64encode(
            zlib.compress(cf_json_bytes, level=1)
        ).decode("ascii")
    raw_txt = json.dumps(disk_state, ensure_ascii=False, separators=(",", ":"))
    path.write_text(raw_txt, encoding="utf-8")
    try:
        st = path.stat()
        with _DB_SYNC_LOCK:
            if len(_RECENT_ANALYSIS_STATE_MEM_CACHE) >= 8:
                _RECENT_ANALYSIS_STATE_MEM_CACHE.pop(next(iter(_RECENT_ANALYSIS_STATE_MEM_CACHE)), None)
            _RECENT_ANALYSIS_STATE_MEM_CACHE[str(path.resolve())] = (int(st.st_mtime_ns), int(st.st_size), mem_state)
    except OSError:
        pass

def canonical_from_payload(conn: sqlite3.Connection, raw_name: str) -> str:
    alias_map = read_alias_map(conn)
    canonicals, matched = normalize_mirna_names(raw_name, alias_map)
    if len(canonicals) > 1:
        raise ValueError(
            f"miRNA name is ambiguous across multiple miRBase IDs: {raw_name}. "
            "Select an explicit hsa-miRBase ID."
        )
    canonical = canonicals[0]
    if not matched:
        row = conn.execute(
            "SELECT canonical_name FROM mirna_catalog WHERE canonical_name = ?",
            (canonical,),
        ).fetchone()
        if row is None:
            raise ValueError(f"miRNA is not registered in the miRBase map: {raw_name}")
    return canonical

def min_positive_expression(weights: dict[str, float]) -> float:
    positives = [value for value in weights.values() if value > 0]
    return min(positives) if positives else 1.0

def is_targetscan_registered(conn: sqlite3.Connection, canonical_name: str) -> bool:
    row = conn.execute(
        """
        SELECT 1
        FROM targetscan_family_member m
        JOIN target_prediction p ON p.targetscan_family = m.targetscan_family
        WHERE m.canonical_name = ?
        LIMIT 1
        """,
        (canonical_name,),
    ).fetchone()
    return row is not None

def require_current_mirna_naming(state: dict[str, Any]) -> None:
    if state.get("mirnaNamingScheme") != MIRNA_NAMING_SCHEME:
        raise ValueError(
            "This base analysis uses the legacy MirGeneDB naming scheme. "
            "Run the basic analysis again to create a miRBase-compatible job."
        )
    if not isinstance(state.get("correctionR"), dict) or not state.get("correctionR"):
        raise ValueError(
            "This base analysis predates correction parameter R storage. "
            "Run the basic analysis again to generate Data A and correction R."
        )

REQUIRED_STATE_PROVENANCE_KEYS = (
    "ago2PoolMode",
    "ago2LoadingMode",
    "repressionMode",
    "matchingMode",
    "rankCouplingBeta",
    "activeMirnaFraction",
    "repressionStrength",
    "randomSeed",
    "matchedCountsDataA",
    "repressionSumsDataA",
    "repressionByGeneMirnaDataA",
    "activeCountsByMirnaDataA",
    "correctedVirtualMrnaMoleculesDataA",
)

def compute_reference_db_content_hash(db_path: Path) -> str:
    """Compute a lossless 64-hex SHA-256 content digest synchronized with `_get_db_binding_site_bundle`."""
    resolved = db_path.resolve()
    conn = sqlite3.connect(resolved)
    try:
        _bundle, digest = _get_synchronized_db_bundle_and_hash(conn)
        return digest
    finally:
        conn.close()

def require_compatible_analysis_state(
    state: dict[str, Any],
    db_path: Path | None = None,
    *,
    conn: sqlite3.Connection | None = None,
) -> None:
    """Reject legacy, version-mismatched, or DB-mismatched base states so Data A and Data B share identical conditions."""
    require_current_mirna_naming(state)
    missing = [k for k in REQUIRED_STATE_PROVENANCE_KEYS if k not in state or state.get(k) is None]
    if missing:
        raise ValueError(
            f"This base analysis state predates v1.1 model/allocation provenance fields (missing: {', '.join(missing)}), "
            "so the original Data A conditions cannot be reconstructed identically. "
            "Run the Step 1 basic analysis again."
        )
    if state.get("modelVersion") != MODEL_VERSION:
        raise ValueError(
            f"Model version mismatch: base analysis state has modelVersion={state.get('modelVersion')!r}, "
            f"expected {MODEL_VERSION!r}. Run the Step 1 basic analysis again."
        )
    if state.get("analysisStateSchemaVersion") != ANALYSIS_STATE_SCHEMA_VERSION:
        raise ValueError(
            f"Analysis state schema version mismatch: got {state.get('analysisStateSchemaVersion')!r}, "
            f"expected {ANALYSIS_STATE_SCHEMA_VERSION}. Run the Step 1 basic analysis again."
        )
    stored_db_hash = state.get("dbContentHash")
    if not isinstance(stored_db_hash, str) or not stored_db_hash.strip():
        raise ValueError(
            "Base analysis state is missing reference database content hash (dbContentHash). "
            "Run the Step 1 basic analysis again."
        )
    if conn is not None:
        _b_chk, current_db_hash = _get_synchronized_db_bundle_and_hash(conn)
        if stored_db_hash != current_db_hash:
            raise ValueError(
                f"Reference database content mismatch between Step 1 ({stored_db_hash}) and Step 2 ({current_db_hash}). "
                "Data A and Data B must use the identical reference database. Run the Step 1 basic analysis again."
            )
    elif db_path is not None:
        current_db_hash = compute_reference_db_content_hash(db_path)
        if stored_db_hash != current_db_hash:
            raise ValueError(
                f"Reference database content mismatch between Step 1 ({stored_db_hash}) and Step 2 ({current_db_hash}). "
                "Data A and Data B must use the identical reference database. Run the Step 1 basic analysis again."
            )
    parse_ago2_pool_mode(state.get("ago2PoolMode"))
    parse_ago2_loading_mode(state.get("ago2LoadingMode"))
    parse_repression_mode(state.get("repressionMode"))
    if state.get("matchingMode") not in VALID_MATCHING_MODES:
        raise ValueError("Invalid matchingMode in base analysis state. Run the Step 1 basic analysis again.")
    for dict_key in (
        "matchedCountsDataA",
        "repressionSumsDataA",
        "repressionByGeneMirnaDataA",
        "activeCountsByMirnaDataA",
    ):
        if not isinstance(state.get(dict_key), dict):
            raise ValueError(f"Corrupted {dict_key} in base analysis state. Run the Step 1 basic analysis again.")

def _check_state_with_pinned_conn(
    state: dict[str, Any],
    db_path: Path,
    conn: sqlite3.Connection,
    pinned_db_hash: str,
) -> None:
    """Validate Step 1/Step 2 compatibility against `conn`'s pinned snapshot (supporting test wrappers cleanly)."""
    target_fn = getattr(require_compatible_analysis_state, "side_effect", None)
    sig_fn = target_fn if callable(target_fn) else require_compatible_analysis_state
    params = inspect.signature(sig_fn).parameters
    accepts_kw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    if "conn" in params or accepts_kw:
        if "db_path" in params or accepts_kw:
            require_compatible_analysis_state(state, db_path=db_path, conn=conn)
        else:
            require_compatible_analysis_state(state, db_path, conn=conn)
    else:
        require_compatible_analysis_state(state, db_path)
    if state.get("dbContentHash") != pinned_db_hash:
        raise ValueError(
            f"Reference database content mismatch between Step 1 ({state.get('dbContentHash')}) and Step 2 ({pinned_db_hash}). "
            "Data A and Data B must use the identical reference database. Run the Step 1 basic analysis again."
        )

from mirage_core.ago2_ip_and_funnel import (
    VALID_POST_AGO2_IP_DENOMINATOR_SCOPES,
    _parse_ago2_ip_table_preserving_denominator,
    _reclassify_and_rebuild_perturbation_tables,
    compute_prediction_funnel_and_layers,
    enrich_perturbation_rows_and_recommendations,
    parse_ago2_ip_replicate_aggregation_mode,
    parse_baseline_ago2_ip_payload,
    parse_locus_share_param,
    parse_post_perturbation_ago2_ip,
    resolve_perturbation_plan_and_weights,
)

from mirage_core.dose_series import (
    _REPLICATE_NA_TOKENS,
    _median_float,
    _parse_isoform_ratio_dict,
    _parse_observed_effect_table,
    _parse_replicate_matrix_and_design,
    _student_t_upper_tail_p,
    assess_sample_design_identifiability,
    evaluate_multistage_dose_calibration_series,
    run_option_mimic_dose_response,
)

from mirage_core.mediation_pathway import (
    run_option_mediation_verification,
    verify_specific_mediation_pathway,
)

from mirage_core.reverse_engine import (
    _run_option_reverse_mirage_impl,
    run_option_reverse_mirage,
)


# Cohesive domain module re-exports (`P2-4`: preserving 3-quantity derepression contract `calibrated_ago2_eviction_log2fc` & `threeTabCandidateRows` and 100% `server.analysis` monkeypatch parity)
from mirage_core.tf_cascade import (
    _bound_continuous_tf_drive_box,
    _compute_continuous_tf_drive,
    get_tf_coregulation_model,
    propagate_tf_cascade,
)

from mirage_core.site_and_isoform_scanning import (
    SiteAffinityOverrideKey,
    VALID_SITE_COORDINATE_SYSTEMS,
    _auto_scan_utr_profiles_for_guide,
    _compute_utr_profile_site_retention,
    _format_canonical_site_override_key,
    _isoform_entry_retains_site,
    _json_loads_reject_duplicate_keys,
    _lookup_site_affinity_override,
    _lookup_site_isoform_override,
    _normalize_site_coordinate_system,
    _normalize_site_override_owner,
    _normalize_site_override_tx_selector,
    _serialize_site_affinity_overrides,
    determine_utr_usage_mode,
    evaluate_family_gene_with_site_usage,
    load_candidates,
    parse_site_affinity_overrides,
    parse_site_isoform_ratios,
    parse_utr_isoform_profiles,
    resolve_site_availability_for_gene,
    validate_site_affinity_overrides_against_utr_profiles,
)

from mirage_core.discrete_matching import (
    build_candidate_molecules,
    build_family_molecule_schedule,
    count_blocking_pairs_1to1,
    match_row,
    molecule_acceptance_quality,
    run_greedy_matching,
    run_stable_da_matching,
)

from mirage_core.coupled_langmuir_solver import (
    _effective_continuous_ago2_occupancy,
    _eval_interval_dp_lnz_occupancies_and_cov,
    _eval_interval_dp_lnz_occupancies_and_jacobian,
    _eval_interval_dp_occupancies,
    _eval_interval_dp_occupancies_and_jacobian,
    _interval_dp_marginal_ratio_ba,
    _logaddexp_pair,
    _solve_1d_langmuir_free_guide,
    _solve_linear_system_m_matrix,
    _solve_spd_linear_system_cholesky,
    run_continuous_langmuir_simulation,
    simulate_expression_profile,
)
from mirage_core.coupled_transcriptome_compiler import (
    compile_coupled_transcriptome_solver,
    solve_dose_grid_lfc_from_coupled_snapshot,
)

from mirage_core.baseline_and_state import (
    _compute_db_signature,
    _merge_utr_isoform_profiles_preserving_sequences,
    build_effective_model_config_and_hash,
    build_option_provenance,
    recompute_baseline_data_a_for_effective_config,
    resolve_step2_effective_model_config,
    resolve_step2_execution_context,
    run_analysis,
)

from mirage_core.perturbation_orchestrator import (
    run_option_mirna_perturbation,
)

run_option_mirna_amplification = run_option_mirna_perturbation

from mirage_core.isomir_and_stoichiometry import (
    _EXPERIMENTAL_SITE_TYPE_PRIORS,
    _RNA_REVCOMP_TABLE,
    _align_5p_cleavage_shift,
    _annotate_verified_db_sites_on_utr_profiles,
    _average_ranks,
    _classify_db_gene_affinity_source,
    _derive_shifted_seed_sites_for_pair,
    _normalize_canonical_site_type_label,
    _normalize_custom_mature_sequence,
    _parse_experimental_isomir_sites,
    _parse_optional_chimera_reads,
    _resolve_experimental_site_affinity,
    _rna_revcomp,
    _scan_canonical_mirna_hits_in_utr,
    _spearman_corr_pure,
    compute_standard_average_precision,
    compute_tie_aware_roc_auc,
    compute_tie_aware_topk_metrics,
    consolidate_gene_utr_sequence_isoforms,
    discover_verified_isomir_catalog,
    isomir_precursor_arm_key,
    isomir_weights,
    parse_utr_sequences_payload,
    percentage_value,
    run_option_isomir,
    run_option_stoichiometry_sensitivity,
    scan_utr_sequences_for_mirna_sites,
    verify_5p_isomir_relationship,
)
