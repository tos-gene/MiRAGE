"""Reverse MiRAGE FWL WLS simultaneous driver inference, null calibration & collinear subspace disambiguation engine."""
from __future__ import annotations

import base64
from collections import Counter
import gzip
import itertools
import math
from pathlib import Path
import random
import sqlite3
from typing import Any
import uuid

from mirage_core._runtime import engine_proxy as _ec

__all__ = [
    '_run_option_reverse_mirage_impl',
    'run_option_reverse_mirage',
]

def run_option_reverse_mirage(
    db_path: Path,
    payload: dict[str, Any],
    results_root: Path,
    *,
    transient_observed_path: Path | None = None,
    transient_observed_label: str | None = None,
) -> dict[str, Any]:
    """Infer candidate seed families via competitive target-concordance enrichment from observed RNA-seq."""
    job_id = str(payload.get("jobId") or "").strip()
    if not job_id:
        raise ValueError("jobId is required.")
    with _ec._open_pinned_reference_snapshot(db_path) as (conn, site_bundle, pinned_db_hash):
        return _run_option_reverse_mirage_impl(
            db_path,
            payload,
            results_root,
            conn=conn,
            site_bundle=site_bundle,
            pinned_db_hash=pinned_db_hash,
            transient_observed_path=transient_observed_path,
            transient_observed_label=transient_observed_label,
        )


def _run_option_reverse_mirage_impl(
    db_path: Path,
    payload: dict[str, Any],
    results_root: Path,
    *,
    conn: sqlite3.Connection,
    site_bundle: dict[str, Any],
    pinned_db_hash: str,
    transient_observed_path: Path | None = None,
    transient_observed_label: str | None = None,
) -> dict[str, Any]:
    """Snapshot-pinned implementation of Reverse MiRAGE with 4-level donor/biosample/re-measurement/batch inference."""
    job_id = str(payload.get("jobId") or "").strip()
    option_run_id = uuid.uuid4().hex[:10]

    raw_scope = str(payload.get("targetScoreScope") or "auto").strip().lower() or "auto"
    if raw_scope not in {"auto", "sample_isoform_weighted", "sample_effective", "reference_db_unadjusted", "reference_db"}:
        raise ValueError(
            "targetScoreScope must be 'auto', 'sample_isoform_weighted', or 'reference_db_unadjusted'."
        )

    in_mem_st = payload.get("_inMemoryState")
    state = in_mem_st if isinstance(in_mem_st, dict) else _ec.load_analysis_state(results_root, job_id)
    _ec._check_state_with_pinned_conn(state, db_path, conn, pinned_db_hash)
    data_a = {str(k): float(v) for k, v in (state.get("dataA") or {}).items()}
    zero_ctrl = {
        str(g): 0.0
        for g in (state.get("baselineMeasuredZeroGenes") or [])
        if str(g) and str(g) not in data_a
    }
    control_measured_tpm = {**zero_ctrl, **data_a}
    correction_r = {str(k): float(v) for k, v in (state.get("correctionR") or {}).items()}
    base_weights = {str(k): float(v) for k, v in (state.get("mirnaWeights") or {}).items()}
    raw_base_weights = {
        str(k): float(v)
        for k, v in (state.get("rawMirnaWeights") or base_weights).items()
    }
    if not data_a:
        raise ValueError("Data A was not found in base analysis state.")

    state_iso_ratios = _ec._parse_isoform_ratio_dict(state.get("geneIsoformRatios"))
    payload_iso_ratios = _ec._parse_isoform_ratio_dict(payload.get("geneIsoformRatios"))
    merged_iso_ratios: dict[str, float] | None = (
        {**(state_iso_ratios or {}), **(payload_iso_ratios or {})}
        if (state_iso_ratios or payload_iso_ratios)
        else None
    )

    state_utr_profiles = _ec.parse_utr_isoform_profiles(state.get("utrIsoformProfiles"))
    payload_utr_profiles = _ec.parse_utr_isoform_profiles(payload.get("utrIsoformProfiles"))
    state_utr_seq_entries = list(state.get("utrSequenceEntries") or [])
    raw_rev_utr_in = (
        payload.get("utrSequences")
        if payload.get("utrSequences") is not None
        else payload.get("utrSequencesText")
    )
    payload_utr_seq_entries = _ec.parse_utr_sequences_payload(raw_rev_utr_in) if raw_rev_utr_in is not None else []
    active_utr_seq_entries = payload_utr_seq_entries if payload_utr_seq_entries else state_utr_seq_entries
    seq_utr_profiles = (
        _ec.consolidate_gene_utr_sequence_isoforms(
            [dict(x) for x in active_utr_seq_entries],
            gene_isoform_ratios=merged_iso_ratios,
        )[1]
        if active_utr_seq_entries
        else None
    )
    merged_utr_profiles = _ec._merge_utr_isoform_profiles_preserving_sequences(
        _ec._merge_utr_isoform_profiles_preserving_sequences(seq_utr_profiles, state_utr_profiles),
        payload_utr_profiles,
    )
    rev_masked_sites = (_ec._parse_masked_site_keys(state.get("maskedSiteKeys")) or set()) | (
        _ec._parse_masked_site_keys(payload.get("maskedSiteKeys")) or set()
    )
    rev_masked_sites_opt = rev_masked_sites if rev_masked_sites else None
    rev_aff_overrides: dict[Any, Any] | None = None
    for ov_src in (
        state.get("physicalSiteAffinityOverrides") or state.get("siteAffinityOverrides"),
        payload.get("physicalSiteAffinityOverrides") or payload.get("siteAffinityOverrides"),
    ):
        parsed_ov = _ec.parse_site_affinity_overrides(ov_src) if ov_src is not None else None
        if parsed_ov:
            if rev_aff_overrides is None:
                rev_aff_overrides = {}
            rev_aff_overrides.update(parsed_ov)

    state_site_ratios = _ec.parse_site_isoform_ratios(state.get("siteIsoformRatios"))
    payload_site_ratios = _ec.parse_site_isoform_ratios(payload.get("siteIsoformRatios"))
    merged_site_ratios: dict[str, dict[str, float]] | None = None
    if state_site_ratios or payload_site_ratios:
        merged_site_ratios = {g: dict(m) for g, m in (state_site_ratios or {}).items()}
        for g, m in (payload_site_ratios or {}).items():
            merged_site_ratios.setdefault(g, {}).update(m)

    has_any_sample_utr = bool(merged_iso_ratios or merged_utr_profiles or merged_site_ratios)
    if raw_scope in {"reference_db_unadjusted", "reference_db"}:
        active_target_scope = "reference_db_unadjusted"
    elif has_any_sample_utr:
        active_target_scope = "sample_isoform_weighted"
    else:
        active_target_scope = "reference_db_default"

    obs_gene_col = str(payload.get("observedGeneColumn") or "").strip() or None
    obs_val_col = str(payload.get("observedValueColumn") or "").strip() or None
    obs_len_col = str(payload.get("observedLengthColumn") or "").strip() or None
    obs_inp_unit = str(payload.get("observedInputUnit") or "auto").strip() or "auto"
    raw_scope_alias = str(payload.get("perturbationScope") or "").strip().lower()
    scope_alias_map = {
        "acute_single_perturbation": "acute_single",
        "acute_perturbation": "acute",
        "chronic_perturbation": "chronic",
    }
    raw_timeframe = (
        str(payload.get("perturbationTimeframe") or scope_alias_map.get(raw_scope_alias, raw_scope_alias) or "auto")
        .strip()
        .lower()
        or "auto"
    )
    state_input_type = str(state.get("inputType") or "").strip().lower()
    state_ip_denom = str((state.get("baselineAgo2IpMeasurement") or {}).get("denominatorScope") or "").strip().lower()
    payload_panel_scope = str(
        payload.get("baselinePanelScope") or payload.get("baselinePanelCompleteness") or ""
    ).strip().lower()
    is_partial_baseline_panel = bool(
        state_input_type in {"qpcr", "microarray"}
        or state_ip_denom == "targeted_partial_panel"
        or payload_panel_scope in {"targeted_partial_panel", "partial", "partial_panel"}
        or not raw_base_weights
    )
    allowed_timeframes = {
        "auto",
        "unknown",
        "acute",
        "acute_single",
        "acute_dual_cotransfection",
        "chronic",
        "steady_state",
    }
    if raw_timeframe not in allowed_timeframes:
        raise ValueError(
            f"perturbationTimeframe must be one of {sorted(allowed_timeframes)}."
        )
    raw_modality = str(payload.get("perturbationModality") or "unknown").strip().lower() or "unknown"
    is_chronic_reverse_scope = (
        raw_timeframe in {"chronic", "steady_state"}
        or raw_modality in {"crispr_ko", "stable_knockout", "disease_observational"}
    )
    is_explicit_acute_scope = (
        raw_timeframe in {"acute", "acute_single", "acute_dual_cotransfection"}
        and not is_chronic_reverse_scope
    )
    if is_chronic_reverse_scope:
        rev_domain_class = "out_of_domain_secondary_remodeling_dominated"
    elif is_explicit_acute_scope:
        rev_domain_class = "validated_primary_acute_domain"
    else:
        rev_domain_class = "unknown_scope"

    applicability_scope = {
        "validatedPrimaryScope": "acute_single_or_dual_mirna_perturbation_ranking",
        "perturbationTimeframe": raw_timeframe,
        "perturbationModality": raw_modality,
        "inValidatedPrimaryDomain": is_explicit_acute_scope,
        "domainClassification": rev_domain_class,
        "chronicSteadyStateCaveat": (
            "Reverse MiRAGE is validated primarily for acute (24-48h) direct target-shift driver ranking; in chronic KO/KD or "
            "long-term steady-state contrasts, secondary transcriptional and network remodeling frequently dominates and can "
            "displace the true deleted miRNA family well below top ranks."
        ),
        "unknownScopeCaveat": (
            "When perturbation timeframe/modality is unspecified ('auto' or 'unknown'), descriptive target-shift rankings are "
            "reported under 'unknown_scope' without claiming validated acute driver identification."
        ),
    }

    obs_warnings: list[str] = []
    if is_chronic_reverse_scope:
        obs_warnings.append(
            "適用範囲外（慢性KO・定常状態）の明示警告 [out_of_domain_secondary_remodeling_dominated]: "
            "Reverse MiRAGEの主要検証領域は急性摂動（24〜48h）における直接標的シフトからの上位候補順位付けです。"
            "慢性KO/KDや長期定常状態では二次的な転写・経路再編成が直接脱抑制を上回り、真の欠失miRNAが下位に沈む場合があります。"
        )
    elif not is_explicit_acute_scope:
        obs_warnings.append(
            "時間軸未指定・適用範囲留保 [unknown_scope]: 摂動後の経過時間・実験方式が未指定（auto / unknown）のため、"
            "記述的な標的濃縮順位は算出しますが、急性（24〜48h）一次検証領域とは判定しません（inValidatedPrimaryDomain=False）。"
        )
    obs_se_by_gene: dict[str, float] = {}
    replicate_std_residuals: dict[str, list[float]] | None = None
    replicate_log_ctrl: list[dict[str, float]] | None = None
    replicate_log_trt: list[dict[str, float]] | None = None
    ctrl_blocks: list[str] | None = None
    trt_blocks: list[str] | None = None
    ctrl_units: list[str] | None = None
    trt_units: list[str] | None = None
    ctrl_biosamples: list[str] | None = None
    trt_biosamples: list[str] | None = None
    unmeasured_in_replicates_excluded = 0
    unmapped_identifiers_excluded = 0
    statistical_input_mode = "single_sample_tpm"

    ctrl_reps_raw = payload.get("controlReplicates")
    trt_reps_raw = (
        payload.get("treatmentReplicates")
        if payload.get("treatmentReplicates") is not None
        else payload.get("observedReplicates")
    )
    rep_matrix_text = str(payload.get("replicateMatrixText") or "").strip()
    rep_design_text = str(payload.get("replicateDesignText") or "").strip()
    custom_lfc_raw = payload.get("customObservedLfc")
    effect_text_raw = str(payload.get("observedEffectText") or payload.get("effectTableText") or "").strip()
    custom_obs = payload.get("customObservedTpm")

    if rep_matrix_text and not (isinstance(ctrl_reps_raw, list) and isinstance(trt_reps_raw, list)):
        (
            ctrl_reps_raw,
            trt_reps_raw,
            parsed_cb,
            parsed_tb,
            parsed_cu,
            parsed_tu,
            parsed_rep_prov,
        ) = _ec._parse_replicate_matrix_and_design(rep_matrix_text, rep_design_text)
        ctrl_blocks = parsed_cb
        trt_blocks = parsed_tb
        ctrl_units = parsed_cu
        trt_units = parsed_tu
        ctrl_biosamples = parsed_rep_prov.get("controlBiosamples")
        trt_biosamples = parsed_rep_prov.get("treatmentBiosamples")
        unmapped_identifiers_excluded += int(parsed_rep_prov.get("unmappedIdentifierRows") or 0)
    else:
        parsed_rep_prov = None

    if isinstance(ctrl_reps_raw, list) and isinstance(trt_reps_raw, list) and ctrl_reps_raw and trt_reps_raw:
        if len(ctrl_reps_raw) < 1 or len(trt_reps_raw) < 1:
            raise ValueError("controlReplicates and treatmentReplicates require at least 1 sample per group.")
        statistical_input_mode = "multi_replicate_matrix"
        sparse_zero_fill = bool(payload.get("sparseZeroFill", False))
        raw_universe = payload.get("measuredGeneUniverse")
        universe_genes: set[str] | None = None
        if sparse_zero_fill:
            if not isinstance(raw_universe, (list, tuple, set)) or not raw_universe:
                raise ValueError(
                    "sparseZeroFill=True requires an explicit non-empty measuredGeneUniverse list declaring the common assayed gene set."
                )
            universe_genes = {_ec.normalize_gene_symbol(str(g)) for g in raw_universe if _ec.normalize_gene_symbol(str(g))}
            if len(universe_genes) < 5:
                raise ValueError("measuredGeneUniverse must contain at least 5 valid gene identifiers.")

        def _validate_and_clean_rep_dict(rdict: Any, label: str) -> dict[str, float]:
            nonlocal unmapped_identifiers_excluded
            if not isinstance(rdict, dict) or not rdict:
                raise ValueError(f"{label} must be a non-empty gene->abundance dict.")
            clean_r: dict[str, float] = {}
            for raw_k, raw_v in rdict.items():
                if raw_v is None:
                    continue
                if isinstance(raw_v, bool):
                    raise ValueError(f"Boolean value is not valid for gene {raw_k!r} in {label}.")
                ks = str(raw_k).strip()
                if not ks:
                    continue
                gnorm = _ec.normalize_gene_symbol(ks)
                if not gnorm:
                    unmapped_identifiers_excluded += 1
                    continue
                try:
                    fval = float(raw_v)
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"Non-numeric expression value {raw_v!r} for {raw_k!r} in {label}.") from exc
                if not math.isfinite(fval) or fval < 0.0:
                    raise ValueError(
                        f"Invalid expression value ({raw_v!r}) for {raw_k!r} in {label}; values must be finite and >= 0."
                    )
                clean_r[gnorm] = clean_r.get(gnorm, 0.0) + fval
            if universe_genes is not None:
                for ug in universe_genes:
                    if ug not in clean_r:
                        clean_r[ug] = 0.0
            return clean_r

        raw_clean_ctrl = [
            _validate_and_clean_rep_dict(rdict, f"controlReplicates[{idx_r}]")
            for idx_r, rdict in enumerate(ctrl_reps_raw)
        ]
        raw_clean_trt = [
            _validate_and_clean_rep_dict(rdict, f"treatmentReplicates[{idx_r}]")
            for idx_r, rdict in enumerate(trt_reps_raw)
        ]
        all_raw_clean = raw_clean_ctrl + raw_clean_trt
        genes_union_all_reps = set().union(*(r.keys() for r in all_raw_clean))
        genes_measured_all_reps = set.intersection(*(set(r.keys()) for r in all_raw_clean))
        unmeasured_in_replicates_excluded = len(genes_union_all_reps - genes_measured_all_reps)
        if len(genes_measured_all_reps) < 5:
            raise ValueError(
                f"Too few genes measured across all control and treatment replicates ({len(genes_measured_all_reps)} < 5); "
                "omitted keys are treated as unmeasured rather than 0 unless sparseZeroFill=True with measuredGeneUniverse."
            )

        norm_ctrl_reps = [
            _ec.normalize_weights_to_tpm({g: r[g] for g in genes_measured_all_reps}, _ec.TPM_TOTAL, preserve_zeros=True)
            for r in raw_clean_ctrl
        ]
        norm_trt_reps = [
            _ec.normalize_weights_to_tpm({g: r[g] for g in genes_measured_all_reps}, _ec.TPM_TOTAL, preserve_zeros=True)
            for r in raw_clean_trt
        ]

        raw_blocks = (
            payload.get("replicateBlocks")
            if payload.get("replicateBlocks") is not None
            else payload.get("replicateBatches")
        )
        if raw_blocks is not None:
            if not isinstance(raw_blocks, dict):
                raise ValueError("replicateBlocks must be a dict with 'control' and 'treatment' lists.")
            cb = raw_blocks.get("control")
            tb = raw_blocks.get("treatment")
            if not isinstance(cb, list) or not isinstance(tb, list):
                raise ValueError("replicateBlocks['control'] and replicateBlocks['treatment'] must be lists.")
            if len(cb) != len(norm_ctrl_reps) or len(tb) != len(norm_trt_reps):
                raise ValueError(
                    f"replicateBlocks length mismatch: got {len(cb)} control and {len(tb)} treatment block IDs "
                    f"for {len(norm_ctrl_reps)} control and {len(norm_trt_reps)} treatment replicates."
                )
            cb_s = [str(x).strip() for x in cb]
            tb_s = [str(x).strip() for x in tb]
            if any(cb_s + tb_s):
                if not all(cb_s + tb_s):
                    raise ValueError("replicateBlocks contains empty block IDs; provide a block ID for every sample.")
                ctrl_blocks = cb_s
                trt_blocks = tb_s

        raw_units = (
            payload.get("replicateUnits")
            if payload.get("replicateUnits") is not None
            else (payload.get("donorIds") if payload.get("donorIds") is not None else payload.get("cloneIds"))
        )
        if raw_units is not None:
            if not isinstance(raw_units, dict):
                raise ValueError("replicateUnits must be a dict with 'control' and 'treatment' lists.")
            cu = raw_units.get("control")
            tu = raw_units.get("treatment")
            if not isinstance(cu, list) or not isinstance(tu, list):
                raise ValueError("replicateUnits['control'] and replicateUnits['treatment'] must be lists.")
            if len(cu) != len(norm_ctrl_reps) or len(tu) != len(norm_trt_reps):
                raise ValueError(
                    f"replicateUnits length mismatch: got {len(cu)} control and {len(tu)} treatment unit IDs "
                    f"for {len(norm_ctrl_reps)} control and {len(norm_trt_reps)} treatment replicates."
                )
            cu_s = [str(x).strip() for x in cu]
            tu_s = [str(x).strip() for x in tu]
            if any(cu_s + tu_s):
                if not all(cu_s + tu_s):
                    raise ValueError("replicateUnits contains empty unit IDs; provide a unit ID for every sample.")
                ctrl_units = cu_s
                trt_units = tu_s

        raw_biosamples = (
            payload.get("replicateSampleUnits")
            if payload.get("replicateSampleUnits") is not None
            else payload.get("biosampleIds")
        )
        if raw_biosamples is not None:
            if not isinstance(raw_biosamples, dict):
                raise ValueError("replicateSampleUnits must be a dict with 'control' and 'treatment' lists.")
            cs_u = raw_biosamples.get("control")
            ts_u = raw_biosamples.get("treatment")
            if not isinstance(cs_u, list) or not isinstance(ts_u, list):
                raise ValueError("replicateSampleUnits['control'] and replicateSampleUnits['treatment'] must be lists.")
            if len(cs_u) != len(norm_ctrl_reps) or len(ts_u) != len(norm_trt_reps):
                raise ValueError(
                    f"replicateSampleUnits length mismatch: got {len(cs_u)} control and {len(ts_u)} treatment biosample IDs "
                    f"for {len(norm_ctrl_reps)} control and {len(norm_trt_reps)} treatment replicates."
                )
            cs_s = [str(x).strip() for x in cs_u]
            ts_s = [str(x).strip() for x in ts_u]
            if any(cs_s + ts_s):
                if not all(cs_s + ts_s):
                    raise ValueError("replicateSampleUnits contains empty biosample IDs; provide an ID for every sample.")
                overlap_bs = sorted(set(cs_s) & set(ts_s))
                if overlap_bs:
                    raise ValueError(
                        f"Biosample ID(s) {', '.join(overlap_bs[:5])} appear in both control and treatment groups; "
                        "an independently treated biological specimen cannot belong to both groups."
                    )
                ctrl_biosamples = cs_s
                trt_biosamples = ts_s

        all_norm_reps = norm_ctrl_reps + norm_trt_reps
        obs_tpm = {
            g: math.fsum(r[g] for r in norm_trt_reps) / len(norm_trt_reps)
            for g in genes_measured_all_reps
        }
        ctrl_mean_rep = {
            g: math.fsum(r[g] for r in norm_ctrl_reps) / len(norm_ctrl_reps)
            for g in genes_measured_all_reps
        }
        pooled_mean_rep_tpm: dict[str, float] | None = {
            g: math.fsum(r[g] for r in all_norm_reps) / len(all_norm_reps)
            for g in genes_measured_all_reps
        }
        control_measured_tpm = {**control_measured_tpm, **ctrl_mean_rep}
        replicate_log_ctrl = [{g: math.log2(r[g] + 0.5) for g in genes_measured_all_reps} for r in norm_ctrl_reps]
        replicate_log_trt = [{g: math.log2(r[g] + 0.5) for g in genes_measured_all_reps} for r in norm_trt_reps]
        source_label = f"replicate matrix ({len(norm_ctrl_reps)} ctrl vs {len(norm_trt_reps)} trt)"
        obs_input_provenance = parsed_rep_prov or {
            "hasHeader": False,
            "selectedGeneColumn": "replicate_dict_key",
            "selectedValueColumn": "replicate_tpm",
            "requestedInputUnit": "sparse_counts_with_universe" if sparse_zero_fill else "replicate_tpm_matrix",
            "detectedInputUnit": "replicate_tpm_matrix",
            "sparseZeroFillApplied": sparse_zero_fill,
            "unmeasuredInReplicatesExcluded": unmeasured_in_replicates_excluded,
            "unmappedIdentifiersExcluded": unmapped_identifiers_excluded,
            "controlReplicateCount": len(norm_ctrl_reps),
            "treatmentReplicateCount": len(norm_trt_reps),
            "blockPreservingStructure": bool(ctrl_blocks and trt_blocks),
            "biologicalUnitGrouping": bool(ctrl_units and trt_units),
            "biosampleGrouping": bool(ctrl_biosamples and trt_biosamples),
        }
    elif (isinstance(custom_lfc_raw, dict) and custom_lfc_raw) or effect_text_raw:
        statistical_input_mode = "effect_size_and_se"
        if effect_text_raw:
            parsed_lfc, parsed_se, obs_input_provenance = _ec._parse_observed_effect_table(effect_text_raw)
            source_label = "observedEffectText (log2FC + SE)"
        else:
            parsed_lfc = {
                _ec.normalize_gene_symbol(str(k)): float(v)
                for k, v in custom_lfc_raw.items()
                if _ec.normalize_gene_symbol(str(k)) and math.isfinite(float(v))
            }
            raw_se_dict = payload.get("customObservedSe")
            parsed_se = {}
            if isinstance(raw_se_dict, dict):
                for k, v in raw_se_dict.items():
                    gn = _ec.normalize_gene_symbol(str(k))
                    if gn and float(v) > 0.0 and math.isfinite(float(v)):
                        parsed_se[gn] = float(v)
            source_label = "inline log2FC + SE dictionary"
            obs_input_provenance = {
                "hasHeader": False,
                "selectedGeneColumn": "dict_key",
                "selectedValueColumn": "log2FC",
                "selectedSeColumn": "lfcSE" if parsed_se else None,
                "requestedInputUnit": "log2fc_se",
                "detectedInputUnit": "log2fc_se" if parsed_se else "log2fc",
                "conversionFormula": "direct_differential_expression_summary",
            }
        obs_se_by_gene = parsed_se
        obs_tpm = {
            g: max(0.0, (control_measured_tpm.get(g, 1.0) + 0.5) * math.pow(2.0, max(-12.0, min(12.0, lval))) - 0.5)
            for g, lval in parsed_lfc.items()
        }
        direct_lfc_override = parsed_lfc
    elif isinstance(custom_obs, dict) and custom_obs:
        direct_lfc_override = None
        raw_obs: dict[str, float] = {}
        for k, v in custom_obs.items():
            gene = _ec.normalize_gene_symbol(str(k))
            if not gene:
                continue
            fval = float(v)
            if fval < 0:
                raise ValueError(
                    f"Negative expression value ({fval}) for {gene} in customObservedTpm. "
                    "Provide non-negative abundances (explicit 0 is preserved)."
                )
            raw_obs[gene] = raw_obs.get(gene, 0.0) + fval
        obs_tpm = _ec.normalize_weights_to_tpm(raw_obs, _ec.TPM_TOTAL, preserve_zeros=True)
        raw_se_opt = payload.get("customObservedSe")
        if isinstance(raw_se_opt, dict) and raw_se_opt:
            statistical_input_mode = "tpm_with_se"
            for k, v in raw_se_opt.items():
                gn = _ec.normalize_gene_symbol(str(k))
                if gn and float(v) > 0.0 and math.isfinite(float(v)):
                    obs_se_by_gene[gn] = float(v)
        source_label = "inline dictionary"
        obs_input_provenance = {
            "hasHeader": False,
            "selectedGeneColumn": "dict_key",
            "selectedValueColumn": "dict_value",
            "selectedLengthColumn": None,
            "requestedInputUnit": "tpm",
            "detectedInputUnit": "tpm",
            "conversionFormula": "molar_tpm_scaled_to_1e6",
            "candidateValueColumns": ["dict_value"],
        }
    else:
        direct_lfc_override = None
        raw_b64 = str(payload.get("observedRnaBase64") or "").strip()
        raw_name = str(payload.get("observedRnaFileName") or transient_observed_label or "observed_rnaseq.csv").strip()
        raw_text = str(payload.get("observedRnaText") or "").strip()
        if transient_observed_path is not None and transient_observed_path.is_file():
            # True O(1)-memory line-by-line `.gz` / text streaming parse directly from staged upload path (`P2-2`: ~2.5 MiB RSS!)
            obs_lbl = transient_observed_label or raw_name or transient_observed_path.name
            obs_tpm, _obs_zeros, obs_warnings, obs_input_provenance = _ec.parse_rna_table_from_path_with_provenance(
                transient_observed_path,
                obs_lbl,
                preserve_zeros=True,
                gene_column=obs_gene_col,
                value_column=obs_val_col,
                length_column=obs_len_col,
                input_unit=obs_inp_unit,
                invalid_gzip_message="Uploaded gzip observed RNA-seq file is invalid or truncated.",
            )
            source_label = obs_lbl
        elif raw_b64:
            try:
                raw_bytes = base64.b64decode(raw_b64, validate=True)
            except ValueError as exc:
                raise ValueError("Invalid base64 encoding in observedRnaBase64.") from exc
            if raw_name.lower().endswith(".gz") or raw_bytes[:2] == b"\x1f\x8b":
                try:
                    decoded_text = _ec.gzip_decompress_limited(raw_bytes).decode("utf-8", errors="replace")
                except (gzip.BadGzipFile, EOFError) as exc:
                    raise ValueError("Uploaded gzip observed RNA-seq file is invalid or truncated.") from exc
            else:
                decoded_text = raw_bytes.decode("utf-8", errors="replace")
            obs_tpm, _obs_zeros, obs_warnings, obs_input_provenance = _ec.parse_rna_table_with_provenance(
                decoded_text,
                raw_name,
                preserve_zeros=True,
                gene_column=obs_gene_col,
                value_column=obs_val_col,
                length_column=obs_len_col,
                input_unit=obs_inp_unit,
            )
            source_label = raw_name
        elif raw_text:
            obs_tpm, _obs_zeros, obs_warnings, obs_input_provenance = _ec.parse_rna_table_with_provenance(
                raw_text,
                "pasted observed RNA-seq",
                preserve_zeros=True,
                gene_column=obs_gene_col,
                value_column=obs_val_col,
                length_column=obs_len_col,
                input_unit=obs_inp_unit,
            )
            source_label = "pasted observed RNA-seq"
        else:
            raise ValueError("Provide observedRnaText, observedRnaBase64, observedEffectText, or replicate matrices.")

    if statistical_input_mode != "multi_replicate_matrix":
        pooled_mean_rep_tpm = None
    if statistical_input_mode != "effect_size_and_se":
        direct_lfc_override = None

    if pooled_mean_rep_tpm is not None:
        # Strictly permutation-invariant expressed-gene selection across the pooled replicate cohort
        common_genes = sorted(
            g
            for g in control_measured_tpm
            if g in pooled_mean_rep_tpm and (data_a.get(g, 0.0) >= 1.0 or pooled_mean_rep_tpm[g] >= 1.0)
        )
    else:
        common_genes = sorted(
            g
            for g in control_measured_tpm
            if g in obs_tpm and (control_measured_tpm[g] >= 1.0 or obs_tpm[g] >= 1.0 or direct_lfc_override is not None)
        )
    if len(common_genes) < 5:
        raise ValueError("Too few overlapping expressed genes (< 5) between Control Data A and observed RNA-seq.")

    measured_zero_in_obs = sum(1 for g in common_genes if obs_tpm[g] == 0.0)
    measured_zero_in_ctrl = sum(1 for g in common_genes if control_measured_tpm[g] == 0.0)
    unmeasured_in_obs_excluded = sum(
        1 for g, v in control_measured_tpm.items() if v >= 1.0 and g not in obs_tpm
    )

    def _orthonormal_basis_from_columns(raw_cols: list[list[float]], n_dim: int) -> list[list[float]]:
        """Two-pass modified Gram-Schmidt with max-norm pivoting spanning col(X0) (`tol = 1e-9`)."""
        if not raw_cols or n_dim <= 0:
            return []
        rem = [list(c) for c in raw_cols]
        basis: list[list[float]] = []
        while rem and len(basis) < n_dim:
            best_idx = -1
            best_n2 = 0.0
            for idx_c, vec_c in enumerate(rem):
                for _p in range(2):
                    for q_col in basis:
                        proj = math.fsum(vec_c[k] * q_col[k] for k in range(n_dim))
                        for k in range(n_dim):
                            vec_c[k] -= proj * q_col[k]
                n2 = math.fsum(v * v for v in vec_c)
                if n2 > best_n2:
                    best_n2 = n2
                    best_idx = idx_c
            if best_idx < 0 or best_n2 <= 1e-18:
                break
            chosen_v = rem.pop(best_idx)
            inv_n = 1.0 / math.sqrt(best_n2)
            basis.append([v * inv_n for v in chosen_v])
        return basis

    def _project_orth_to_q0(vec: list[float], q0_cols: list[list[float]], n_dim: int) -> tuple[list[float], float]:
        out_v = list(vec)
        for _p in range(2):
            for q_col in q0_cols:
                proj = math.fsum(out_v[k] * q_col[k] for k in range(n_dim))
                for k in range(n_dim):
                    out_v[k] -= proj * q_col[k]
        return out_v, math.fsum(v * v for v in out_v)

    def _build_orthonormal_q2(q1_cols: list[list[float]], n_dim: int) -> list[list[float]]:
        """Two-pass Gram-Schmidt orthonormal basis Q2 spanning col(X)^perp (shape: df_res x n_dim)."""
        target_df = n_dim - len(q1_cols)
        if target_df <= 0:
            return []
        q2_cols: list[list[float]] = []
        for j in range(n_dim):
            vec = [0.0] * n_dim
            vec[j] = 1.0
            for _pass in range(2):
                for u_col in q1_cols:
                    proj = math.fsum(vec[k] * u_col[k] for k in range(n_dim))
                    for k in range(n_dim):
                        vec[k] -= proj * u_col[k]
                for u_col in q2_cols:
                    proj = math.fsum(vec[k] * u_col[k] for k in range(n_dim))
                    for k in range(n_dim):
                        vec[k] -= proj * u_col[k]
            nrm = math.sqrt(math.fsum(v * v for v in vec))
            if nrm > 1e-7:
                q2_cols.append([v / nrm for v in vec])
                if len(q2_cols) == target_df:
                    break
        return q2_cols

    def _student_t_upper_tail_p(t_val: float, df_int: int) -> float:
        """Exact one-sided upper-tail P(T_df > t_val) for integer df >= 1 using closed-form recurrence."""
        if not math.isfinite(t_val):
            return 0.0 if t_val > 0 else 1.0
        if df_int <= 0 or df_int > 240:
            return 0.5 * math.erfc(t_val / math.sqrt(2.0))
        at = abs(t_val)
        if at <= 1e-15:
            return 0.5
        nu = float(df_int)
        denom = nu + at * at
        c_val = nu / denom
        if df_int == 1:
            tail = 0.5 - math.atan(at) / math.pi
        elif df_int % 2 == 1:
            m_half = (df_int - 1) // 2
            term = 1.0
            s_acc = 1.0
            for k_idx in range(1, m_half):
                term *= c_val * (2.0 * k_idx) / (2.0 * k_idx + 1.0)
                s_acc += term
            tail = 0.5 - (math.atan(at / math.sqrt(nu)) + (at * math.sqrt(nu) / denom) * s_acc) / math.pi
        else:
            m_half = df_int // 2
            x_val = at / math.sqrt(denom)
            term = 1.0
            s_acc = 1.0
            for k_idx in range(1, m_half):
                term *= c_val * (2.0 * k_idx - 1.0) / (2.0 * k_idx)
                s_acc += term
            tail = 0.5 * max(0.0, 1.0 - x_val * s_acc)
        tail = max(0.0, min(0.5, tail))
        return tail if t_val >= 0.0 else (1.0 - tail)

    raw_assumed_rho = payload.get("assumedInterGeneCorrelation")
    if raw_assumed_rho is None or str(raw_assumed_rho).strip() == "":
        assumed_inter_gene_corr = 0.01
    else:
        assumed_inter_gene_corr = float(raw_assumed_rho)
        if not math.isfinite(assumed_inter_gene_corr) or not (0.0 <= assumed_inter_gene_corr <= 0.50):
            raise ValueError("assumedInterGeneCorrelation must be between 0.0 and 0.50.")

    raw_donor_agg = (
        str(payload.get("donorAggregationMode") or payload.get("donorAggregationMethod") or "equal_donor_mean")
        .strip()
        .lower()
        or "equal_donor_mean"
    )
    if raw_donor_agg not in {"equal_donor_mean", "random_effects_dl"}:
        raise ValueError("donorAggregationMode must be 'equal_donor_mean' or 'random_effects_dl'.")

    design_identifiability = "single_table_profile_enrichment_only"
    population_inference_status = "unestimable_without_replicates_or_se"
    resolved_estimand_mode = "not_applicable_no_replicates"
    resolved_donor_aggregation = "not_applicable"
    estimable_treatment_contrast = False
    exchangeable_allocations_allowed = False
    design_residual_df: int | None = None
    biological_unit_summary: dict[str, Any] | None = None
    independent_units_summary = "単一表 (反復・SEなし)"
    equivariant_rep_design: dict[str, Any] | None = None
    paired_donor_order: list[str] = []
    per_donor_raw_lfc_by_donor: dict[str, dict[str, float]] = {}
    per_donor_within_ss_df_by_gene: dict[str, list[tuple[float, int, float]]] = {}
    biosample_counts_by_donor: dict[str, dict[str, int]] = {}
    random_effects_lfc_by_gene: dict[str, float] | None = None
    lodo_raw_lfc_by_dropped_donor: dict[str, dict[str, float]] = {}

    def _apply_joint_ols_to_effective_cells(
        eff_profiles: list[dict[str, float]],
        obs_trt_idxs: tuple[int, ...],
        q0_cols: list[list[float]],
        *,
        estimable_label: str,
        zero_df_label: str,
    ) -> tuple[int, float]:
        nonlocal design_identifiability, population_inference_status, estimable_treatment_contrast, replicate_std_residuals
        n_eff = len(eff_profiles)
        obs_t_set = set(obs_trt_idxs)
        t_vec = [1.0 if i in obs_t_set else 0.0 for i in range(n_eff)]
        t_tilde, w_tot = _project_orth_to_q0(t_vec, q0_cols, n_eff)
        if w_tot <= 1e-9:
            return 0, 0.0
        df_res_eff = n_eff - len(q0_cols) - 1
        if df_res_eff < 1:
            design_identifiability = zero_df_label
            population_inference_status = zero_df_label
            estimable_treatment_contrast = False
            replicate_std_residuals = None
            for g in common_genes:
                yv = [eff_profiles[i][g] for i in range(n_eff)]
                obs_lfc[g] = math.fsum(t_tilde[i] * yv[i] for i in range(n_eff)) / w_tot
            obs_warnings.insert(
                0,
                f"実験デザイン自由度不足エラー [{design_identifiability}]: 独立単位/ブロックモデルの残差自由度が "
                f"df={max(0, df_res_eff)} (< 1) のため集団レベルの誤差分散・解析的q値は推定不能 (NA) です（観測差とプロファイル内標的濃縮順位のみ出力）。",
            )
            return 0, w_tot

        design_identifiability = estimable_label
        population_inference_status = "estimable_from_replicates"
        estimable_treatment_contrast = True
        inv_sqrt_w = 1.0 / math.sqrt(w_tot)
        q1_full = list(q0_cols) + [[v * inv_sqrt_w for v in t_tilde]]
        q2_cols = _build_orthonormal_q2(q1_full, n_eff)
        replicate_std_residuals = {}
        raw_s2_eff: dict[str, float] = {}
        for g in common_genes:
            yv = [eff_profiles[i][g] for i in range(n_eff)]
            obs_lfc[g] = math.fsum(t_tilde[i] * yv[i] for i in range(n_eff)) / w_tot
            u_proj = [math.fsum(qcol[i] * yv[i] for i in range(n_eff)) for qcol in q2_cols]
            rss_g = math.fsum(v * v for v in u_proj)
            s2_g = rss_g / float(df_res_eff)
            raw_s2_eff[g] = s2_g
            sd_u = math.sqrt(max(1e-12, s2_g))
            replicate_std_residuals[g] = [v / sd_u for v in u_proj]
        _chi2_med_factors = {1: 0.45493642, 2: 0.69314718, 3: 0.78868826, 4: 0.83917349, 5: 0.86985312}
        chi2_med_div = _chi2_med_factors.get(int(df_res_eff), (1.0 - 2.0 / (9.0 * max(1.0, float(df_res_eff)))) ** 3)
        s0_sq = max(1e-4, _ec._median_float(list(raw_s2_eff.values())) / max(0.25, chi2_med_div))
        d0_eb = 4.0
        df_eb = float(df_res_eff)
        inv_w = 1.0 / w_tot
        for g in common_genes:
            mod_s2 = (d0_eb * s0_sq + df_eb * raw_s2_eff[g]) / (d0_eb + df_eb)
            obs_se_by_gene[g] = math.sqrt(max(1e-6, mod_s2 * inv_w))
        return df_res_eff, w_tot

    def _build_stratified_block_specs(eff_blks: list[str], n_eff_c: int) -> list[dict[str, Any]]:
        n_eff_tot = len(eff_blks)
        specs: list[dict[str, Any]] = []
        for blk in list(dict.fromkeys(eff_blks)):
            c_idxs = [i for i in range(n_eff_c) if eff_blks[i] == blk]
            t_idxs = [i - n_eff_c for i in range(n_eff_c, n_eff_tot) if eff_blks[i] == blk]
            ncb = len(c_idxs)
            ntb = len(t_idxs)
            nb = ncb + ntb
            if ncb > 0 and ntb > 0:
                specs.append(
                    {
                        "block": blk,
                        "pool_idxs": c_idxs + [n_eff_c + ti for ti in t_idxs],
                        "ncb": ncb,
                        "ntb": ntb,
                        "wb": (ncb * ntb) / float(nb),
                    }
                )
        return specs

    # Compute observed LFC, 4-level donor/biosample/re-measurement/batch rank identifiability, and equivariant effective cells
    if replicate_log_ctrl is not None and replicate_log_trt is not None:
        n_c = len(replicate_log_ctrl)
        n_t = len(replicate_log_trt)
        n_obs = n_c + n_t
        obs_lfc = {}
        blocks_supplied = bool(
            ctrl_blocks is not None
            and trt_blocks is not None
            and any(str(b).strip() for b in (ctrl_blocks + trt_blocks))
        )
        biosamples_supplied = bool(
            ctrl_biosamples is not None
            and trt_biosamples is not None
            and any(str(s).strip() for s in (ctrl_biosamples + trt_biosamples))
        )
        units_supplied = bool(
            ctrl_units is not None
            and trt_units is not None
            and any(str(u).strip() for u in (ctrl_units + trt_units))
        )
        explicit_donor_units_supplied = units_supplied
        if biosamples_supplied and not units_supplied:
            # When biosample IDs are provided without donor IDs, each biosample is the independent biological unit
            ctrl_units = list(ctrl_biosamples or [])
            trt_units = list(trt_biosamples or [])
            units_supplied = True

        shared_blocks = (
            sorted(set(ctrl_blocks) & set(trt_blocks))
            if (blocks_supplied and ctrl_blocks is not None and trt_blocks is not None)
            else []
        )
        shared_u: list[str] = []
        if units_supplied and ctrl_units is not None and trt_units is not None:
            c_u_unique = list(dict.fromkeys(ctrl_units))
            t_u_unique = list(dict.fromkeys(trt_units))
            shared_u = sorted(set(c_u_unique) & set(t_u_unique))
            c_bs_tmp = list(ctrl_biosamples) if (biosamples_supplied and ctrl_biosamples is not None) else [f"{u}::ctrl" for u in ctrl_units]
            t_bs_tmp = list(trt_biosamples) if (biosamples_supplied and trt_biosamples is not None) else [f"{u}::trt" for u in trt_units]
            n_bio_specimens = len(dict.fromkeys(c_bs_tmp)) + len(dict.fromkeys(t_bs_tmp))
            biological_unit_summary = {
                "independentControlUnits": len(c_u_unique),
                "independentTreatmentUnits": len(t_u_unique),
                "totalDistinctDonorsOrUnits": len(dict.fromkeys(c_u_unique + t_u_unique)),
                "independentBiosampleCount": n_bio_specimens,
                "totalMeasurementCount": n_obs,
                "technicalRemeasurementsCollapsed": n_obs > n_bio_specimens,
                "sharedBiologicalUnits": shared_u,
                "pairedAcrossTreatment": len(shared_u) > 0,
                "nestedWithinTreatment": len(shared_u) == 0,
                "repeatedMeasuresDetected": (len(c_u_unique) < n_c) or (len(t_u_unique) < n_t) or (n_obs > n_bio_specimens),
            }
        resolved_estimand_mode = _ec.parse_reverse_estimand_mode(
            payload.get("estimandMode"),
            has_donors=bool(explicit_donor_units_supplied and len(shared_u) > 0),
        )

        def _flag_batch_confounded(summary_label: str) -> None:
            nonlocal design_identifiability, population_inference_status, estimable_treatment_contrast, exchangeable_allocations_allowed
            nonlocal design_residual_df, independent_units_summary, replicate_std_residuals
            design_identifiability = "unestimable_batch_confounded"
            population_inference_status = "unestimable_batch_confounded"
            estimable_treatment_contrast = False
            exchangeable_allocations_allowed = False
            design_residual_df = 0
            independent_units_summary = summary_label
            replicate_std_residuals = None
            for g in common_genes:
                mc = math.fsum(r[g] for r in replicate_log_ctrl) / n_c
                mt = math.fsum(r[g] for r in replicate_log_trt) / n_t
                obs_lfc[g] = mt - mc
            obs_warnings.insert(
                0,
                "実験デザイン推定不能エラー [unestimable_batch_confounded]: ドナー/単位とバッチ/ブロックの同時デザイン行列 X0 に対し、"
                "処置列を加えても階数が増加しません（rank([X0, treatment]) == rank(X0)：処置効果とバッチ効果が完全交絡）。"
                "無制約置換へのフォールバックは行わず、有意確率 (p/q) はすべて評価不能 (None) として返します。",
            )

        # Sample-level batch rank check when units are absent or nested
        samp_blk_confounded = False
        if blocks_supplied and ctrl_blocks is not None and trt_blocks is not None and len(shared_u) == 0:
            s_blks_all = list(ctrl_blocks) + list(trt_blocks)
            uniq_sb = list(dict.fromkeys(s_blks_all))
            x0_sb = [[1.0 if s_blks_all[i] == bk else 0.0 for i in range(n_obs)] for bk in uniq_sb]
            q0_sb = _orthonormal_basis_from_columns(x0_sb, n_obs)
            _, w_sb = _project_orth_to_q0([0.0] * n_c + [1.0] * n_t, q0_sb, n_obs)
            if w_sb <= 1e-9:
                samp_blk_confounded = True

        if samp_blk_confounded:
            _flag_batch_confounded("バッチ完全交絡 (推定不能, df=0)")
        elif biological_unit_summary is not None and len(shared_u) > 0:
            # Paired / crossed donors with 4-level separation + explicit estimand choice (Item ③):
            # - "donor_population_mean" (default): computes each donor's within-donor treatment contrast first
            #   and aggregates with equal donor weights (df = D - 1, 2^D donor sign flips; optional DerSimonian-Laird RE when D >= 4),
            #   so heavily sampled donors never flip the population sign!
            # - "treated_biosample_mean": weights by treated biosample count (`~ 0 + donor + batch + trt` across biosamples).
            assert ctrl_units is not None and trt_units is not None
            if biosamples_supplied and ctrl_biosamples is not None and trt_biosamples is not None:
                c_bs_ids = list(ctrl_biosamples)
                t_bs_ids = list(trt_biosamples)
            elif resolved_estimand_mode == "treated_biosample_mean" and not blocks_supplied:
                c_bs_ids = [f"{u}::__ctrl__{idx_s}" for idx_s, u in enumerate(ctrl_units)]
                t_bs_ids = [f"{u}::__trt__{idx_s}" for idx_s, u in enumerate(trt_units)]
            else:
                c_bs_ids = [f"{u}::__ctrl__" for u in ctrl_units]
                t_bs_ids = [f"{u}::__trt__" for u in trt_units]

            bs_to_donor: dict[str, str] = {}
            for bs_id, u_id in zip(c_bs_ids + t_bs_ids, list(ctrl_units) + list(trt_units)):
                prev_u = bs_to_donor.get(bs_id)
                if prev_u is not None and prev_u != u_id:
                    raise ValueError(
                        f"Biosample {bs_id!r} is assigned to multiple donors ({prev_u!r} and {u_id!r}); each biosample must belong to one donor."
                    )
                bs_to_donor[bs_id] = u_id

            c_bio_unique = list(dict.fromkeys(c_bs_ids))
            t_bio_unique = list(dict.fromkeys(t_bs_ids))
            all_bio_unique = c_bio_unique + t_bio_unique
            n_ec = len(c_bio_unique)
            n_eff_p = len(all_bio_unique)
            obs_trt_p = tuple(range(n_ec, n_eff_p))
            all_meas_bs = c_bs_ids + t_bs_ids
            bio_meas_idxs: list[list[int]] = [
                [i for i, bsid in enumerate(all_meas_bs) if bsid == target_bs]
                for target_bs in all_bio_unique
            ]
            eff_u_p = [bs_to_donor[bsid] for bsid in all_bio_unique]

            all_meas_blks = (list(ctrl_blocks) + list(trt_blocks)) if (blocks_supplied and ctrl_blocks is not None and trt_blocks is not None) else []
            uniq_b_p = list(dict.fromkeys(all_meas_blks)) if blocks_supplied else []
            bio_batch_comp: list[list[float]] = []
            bio_batch_int: list[tuple[int, ...]] | None = None
            if blocks_supplied and uniq_b_p:
                lcm_mult = 1
                for idxs_b in bio_meas_idxs:
                    lcm_mult = math.lcm(lcm_mult, max(1, len(idxs_b)))
                    if lcm_mult > 100_000:
                        lcm_mult = 100_000
                        break
                bio_batch_int = []
                for idxs_b in bio_meas_idxs:
                    denom_b = float(max(1, len(idxs_b)))
                    cnt_b = Counter(all_meas_blks[i] for i in idxs_b)
                    comp_vec = [cnt_b.get(bk, 0) / denom_b for bk in uniq_b_p]
                    bio_batch_comp.append(comp_vec)
                    bio_batch_int.append(tuple(int(round(v * lcm_mult)) for v in comp_vec))

            # Label-invariant technical batch-drift removal across re-measured biosamples (`~ 0 + biosample + batch`)
            xb_p_cols: list[list[float]] = []
            xb_p_tilde: list[list[float]] = []
            xtx_p_b: list[list[float]] = []
            has_multi_batch_remeas = bool(
                blocks_supplied
                and len(uniq_b_p) >= 2
                and any(len({all_meas_blks[i] for i in idxs_b}) >= 2 for idxs_b in bio_meas_idxs)
            )
            if has_multi_batch_remeas:
                b_ref_p = uniq_b_p[0]
                for bk in uniq_b_p[1:]:
                    raw_col_p = [1.0 if all_meas_blks[i] == bk else (-1.0 if all_meas_blks[i] == b_ref_p else 0.0) for i in range(n_obs)]
                    tilde_col_p = list(raw_col_p)
                    for idxs_b in bio_meas_idxs:
                        mu_bs = math.fsum(raw_col_p[i] for i in idxs_b) / len(idxs_b)
                        for i in idxs_b:
                            tilde_col_p[i] -= mu_bs
                    xb_p_cols.append(raw_col_p)
                    xb_p_tilde.append(tilde_col_p)
                nb_p = len(xb_p_cols)
                xtx_p_b = [
                    [
                        math.fsum(xb_p_tilde[a][k] * xb_p_tilde[b][k] for k in range(n_obs))
                        + (1e-12 if a == b else 0.0)
                        for b in range(nb_p)
                    ]
                    for a in range(nb_p)
                ]

            eff_profiles_p: list[dict[str, float]] = [{} for _ in range(n_eff_p)]
            for g in common_genes:
                y_all_p = [r[g] for r in replicate_log_ctrl] + [r[g] for r in replicate_log_trt]
                if xb_p_cols:
                    rhs_p = [math.fsum(xb_p_tilde[a][k] * y_all_p[k] for k in range(n_obs)) for a in range(len(xb_p_cols))]
                    gamma_p = _ec._solve_spd_linear_system_cholesky(xtx_p_b, rhs_p)
                    y_adj_p = [
                        y_all_p[k] - math.fsum(xb_p_cols[a][k] * gamma_p[a] for a in range(len(xb_p_cols)))
                        for k in range(n_obs)
                    ]
                else:
                    y_adj_p = y_all_p
                for s_idx, idxs_b in enumerate(bio_meas_idxs):
                    eff_profiles_p[s_idx][g] = math.fsum(y_adj_p[i] for i in idxs_b) / max(1, len(idxs_b))

            x0_cols_p: list[list[float]] = [
                [1.0 if eff_u_p[i] == uk else 0.0 for i in range(n_eff_p)]
                for uk in list(dict.fromkeys(eff_u_p))
            ]
            if blocks_supplied and bio_batch_comp:
                for b_j in range(len(uniq_b_p)):
                    x0_cols_p.append([bio_batch_comp[i][b_j] for i in range(n_eff_p)])
            q0_p = _orthonormal_basis_from_columns(x0_cols_p, n_eff_p)
            t_vec_p, w_check_p = _project_orth_to_q0([1.0 if i >= n_ec else 0.0 for i in range(n_eff_p)], q0_p, n_eff_p)
            n_distinct_donors_p = len(dict.fromkeys(eff_u_p))

            # Precompute within-donor arm means, biosample counts, and per-donor treatment contrasts
            shared_u_set = set(shared_u)
            paired_donor_order = [uk for uk in dict.fromkeys(eff_u_p) if uk in shared_u_set]
            donor_ctrl_bio_idxs = {uk: [i for i in range(n_ec) if eff_u_p[i] == uk] for uk in paired_donor_order}
            donor_trt_bio_idxs = {uk: [i for i in range(n_ec, n_eff_p) if eff_u_p[i] == uk] for uk in paired_donor_order}
            for uk in paired_donor_order:
                biosample_counts_by_donor[uk] = {
                    "control": len(donor_ctrl_bio_idxs[uk]),
                    "treatment": len(donor_trt_bio_idxs[uk]),
                }
            has_multi_biosample_donor = any(
                len(donor_ctrl_bio_idxs[uk]) > 1 or len(donor_trt_bio_idxs[uk]) > 1
                for uk in paired_donor_order
            )

            # Collapse multi-biosample cells to 2D donor-arm means (removing within-(donor,arm) batch drift if present)
            d_ctrl_profiles: list[dict[str, float]] = [{} for _ in paired_donor_order]
            d_trt_profiles: list[dict[str, float]] = [{} for _ in paired_donor_order]
            within_donor_var_by_gene: dict[str, list[float]] = {}
            cell_groups_da = [donor_ctrl_bio_idxs[uk] for uk in paired_donor_order] + [
                donor_trt_bio_idxs[uk] for uk in paired_donor_order
            ]
            xb_da_cols: list[list[float]] = []
            xb_da_tilde: list[list[float]] = []
            xtx_da_b: list[list[float]] = []
            if blocks_supplied and bio_batch_comp and len(uniq_b_p) >= 2 and has_multi_biosample_donor:
                b_dim_da = len(uniq_b_p)
                for b_j in range(1, b_dim_da):
                    raw_col_da = [bio_batch_comp[i][b_j] - bio_batch_comp[i][0] for i in range(n_eff_p)]
                    tilde_col_da = list(raw_col_da)
                    for c_grp in cell_groups_da:
                        if c_grp:
                            mu_da = math.fsum(raw_col_da[i] for i in c_grp) / len(c_grp)
                            for i in c_grp:
                                tilde_col_da[i] -= mu_da
                    if math.fsum(v * v for v in tilde_col_da) > 1e-12:
                        xb_da_cols.append(raw_col_da)
                        xb_da_tilde.append(tilde_col_da)
                if xb_da_cols:
                    nb_da = len(xb_da_cols)
                    xtx_da_b = [
                        [
                            math.fsum(xb_da_tilde[a][k] * xb_da_tilde[b][k] for k in range(n_eff_p))
                            + (1e-12 if a == b else 0.0)
                            for b in range(nb_da)
                        ]
                        for a in range(nb_da)
                    ]

            for uk in paired_donor_order:
                per_donor_raw_lfc_by_donor[uk] = {}
            for g in common_genes:
                yb_all = [eff_profiles_p[i][g] for i in range(n_eff_p)]
                if xb_da_cols:
                    rhs_da = [math.fsum(xb_da_tilde[a][k] * yb_all[k] for k in range(n_eff_p)) for a in range(len(xb_da_cols))]
                    gam_da = _ec._solve_spd_linear_system_cholesky(xtx_da_b, rhs_da)
                    yb_adj = [
                        yb_all[k] - math.fsum(xb_da_cols[a][k] * gam_da[a] for a in range(len(xb_da_cols)))
                        for k in range(n_eff_p)
                    ]
                else:
                    yb_adj = yb_all
                ss_within = 0.0
                df_within = 0
                d_ss_df_list: list[tuple[float, int, float]] = []
                for d_i, uk in enumerate(paired_donor_order):
                    c_id_l = donor_ctrl_bio_idxs[uk]
                    t_id_l = donor_trt_bio_idxs[uk]
                    mc_d = math.fsum(yb_adj[i] for i in c_id_l) / max(1, len(c_id_l))
                    mt_d = math.fsum(yb_adj[i] for i in t_id_l) / max(1, len(t_id_l))
                    d_ctrl_profiles[d_i][g] = mc_d
                    d_trt_profiles[d_i][g] = mt_d
                    per_donor_raw_lfc_by_donor[uk][g] = mt_d - mc_d
                    ss_d = 0.0
                    df_d = 0
                    if len(c_id_l) > 1:
                        ss_c_d = math.fsum((yb_adj[i] - mc_d) ** 2 for i in c_id_l)
                        ss_within += ss_c_d
                        ss_d += ss_c_d
                        df_within += len(c_id_l) - 1
                        df_d += len(c_id_l) - 1
                    if len(t_id_l) > 1:
                        ss_t_d = math.fsum((yb_adj[i] - mt_d) ** 2 for i in t_id_l)
                        ss_within += ss_t_d
                        ss_d += ss_t_d
                        df_within += len(t_id_l) - 1
                        df_d += len(t_id_l) - 1
                    inv_n_d = 1.0 / max(1, len(c_id_l)) + 1.0 / max(1, len(t_id_l))
                    d_ss_df_list.append((ss_d, df_d, inv_n_d))
                per_donor_within_ss_df_by_gene[g] = d_ss_df_list
                if df_within >= 1:
                    s2_w_g = max(1e-6, ss_within / float(df_within))
                    within_donor_var_by_gene[g] = [
                        s2_w_g * (1.0 / max(1, len(donor_ctrl_bio_idxs[uk])) + 1.0 / max(1, len(donor_trt_bio_idxs[uk])))
                        for uk in paired_donor_order
                    ]

            if w_check_p <= 1e-9:
                _flag_batch_confounded("ドナー・バッチ完全交絡 (推定不能, df=0)")
            elif n_distinct_donors_p < 2 or len(paired_donor_order) < 2:
                # Single donor (`D1` only): population-level between-donor inference is NEVER estimable regardless of re-measurements!
                design_identifiability = "pseudoreplicated_single_paired_unit"
                population_inference_status = "pseudoreplicated_single_paired_unit"
                estimable_treatment_contrast = False
                exchangeable_allocations_allowed = True
                design_residual_df = 0
                replicate_std_residuals = None
                for g in common_genes:
                    yv_p = [eff_profiles_p[i][g] for i in range(n_eff_p)]
                    obs_lfc[g] = math.fsum(t_vec_p[i] * yv_p[i] for i in range(n_eff_p)) / w_check_p
                independent_units_summary = (
                    f"ドナー{n_distinct_donors_p}人、処置前後{n_eff_p}試料、測定{n_obs}件、集団推論不可 (df=0)"
                )
                obs_warnings.insert(
                    0,
                    f"単一ドナー反復測定注記 [{design_identifiability}]: {independent_units_summary}。"
                    "同一生物試料の再測定を増やしても独立ドナー数は増えないため、集団レベルのq値は評価不能 (NA/None) とします。",
                )
                equivariant_rep_design = {
                    "kind": "paired_units_joint",
                    "eff_profiles": eff_profiles_p,
                    "n_eff_c": n_ec,
                    "eff_units": eff_u_p,
                    "bio_batch_int": bio_batch_int,
                    "q0_cols": q0_p,
                    "df_res": 0,
                    "obs_trt_idxs": obs_trt_p,
                    "w_tot": w_check_p,
                }
            elif resolved_estimand_mode == "donor_population_mean":
                resolved_donor_aggregation = raw_donor_agg
                n_pd = len(paired_donor_order)
                eff_donor_cells = d_ctrl_profiles + d_trt_profiles
                n_da_tot = 2 * n_pd
                eff_u_da = paired_donor_order + paired_donor_order
                obs_trt_da = tuple(range(n_pd, n_da_tot))
                donor_batch_comp_da: list[list[float]] = []
                donor_batch_int_da: list[tuple[int, ...]] | None = None
                if blocks_supplied and bio_batch_comp and uniq_b_p:
                    lcm_da = 1
                    for c_grp in cell_groups_da:
                        lcm_da = math.lcm(lcm_da, max(1, len(c_grp)))
                        if lcm_da > 100_000:
                            lcm_da = 100_000
                            break
                    if bio_batch_int is not None:
                        lcm_da = min(100_000, lcm_da * 12)
                    donor_batch_int_da = []
                    for c_grp in cell_groups_da:
                        denom_g = float(max(1, len(c_grp)))
                        comp_da = [
                            math.fsum(bio_batch_comp[i][b_j] for i in c_grp) / denom_g
                            for b_j in range(len(uniq_b_p))
                        ]
                        donor_batch_comp_da.append(comp_da)
                        donor_batch_int_da.append(tuple(int(round(v * lcm_da)) for v in comp_da))
                x0_da: list[list[float]] = [
                    [1.0 if eff_u_da[i] == uk else 0.0 for i in range(n_da_tot)]
                    for uk in paired_donor_order
                ]
                if donor_batch_comp_da:
                    for b_j in range(len(uniq_b_p)):
                        x0_da.append([donor_batch_comp_da[i][b_j] for i in range(n_da_tot)])
                q0_da = _orthonormal_basis_from_columns(x0_da, n_da_tot)
                _, w_chk_da = _project_orth_to_q0([1.0 if i >= n_pd else 0.0 for i in range(n_da_tot)], q0_da, n_da_tot)
                if w_chk_da <= 1e-9:
                    _flag_batch_confounded("ドナー集団平均・バッチ完全交絡 (推定不能, df=0)")
                else:
                    df_da, w_tot_da = _apply_joint_ols_to_effective_cells(
                        eff_donor_cells,
                        obs_trt_da,
                        q0_da,
                        estimable_label="estimable_paired_biological_units",
                        zero_df_label="pseudoreplicated_single_paired_unit",
                    )
                    # Optional DerSimonian-Laird random-effects donor-by-treatment mixed estimator when D >= 4
                    if n_pd >= 4:
                        random_effects_lfc_by_gene = {}
                        for g in common_genes:
                            d_vals = [per_donor_raw_lfc_by_donor[uk][g] for uk in paired_donor_order]
                            if g in within_donor_var_by_gene:
                                v_ws = within_donor_var_by_gene[g]
                                w_fe = [1.0 / max(1e-6, vw) for vw in v_ws]
                                sum_w = math.fsum(w_fe)
                                mu_fe = math.fsum(w_fe[i] * d_vals[i] for i in range(n_pd)) / max(1e-12, sum_w)
                                q_het = math.fsum(w_fe[i] * ((d_vals[i] - mu_fe) ** 2) for i in range(n_pd))
                                c_dl = max(1e-9, sum_w - (math.fsum(w * w for w in w_fe) / max(1e-12, sum_w)))
                                tau_sq_dl = max(0.0, (q_het - float(n_pd - 1)) / c_dl)
                                w_re = [1.0 / max(1e-6, v_ws[i] + tau_sq_dl) for i in range(n_pd)]
                                sum_w_re = math.fsum(w_re)
                                mu_re = math.fsum(w_re[i] * d_vals[i] for i in range(n_pd)) / max(1e-12, sum_w_re)
                                random_effects_lfc_by_gene[g] = mu_re
                                if resolved_donor_aggregation == "random_effects_dl":
                                    obs_lfc[g] = mu_re
                                    obs_se_by_gene[g] = math.sqrt(max(1e-6, 1.0 / max(1e-12, sum_w_re)))
                            else:
                                # Equal 1+1 design across D >= 4 donors: equal-weight donor mean is exact DL random-effects estimator
                                random_effects_lfc_by_gene[g] = math.fsum(d_vals) / float(n_pd)
                    elif resolved_donor_aggregation == "random_effects_dl" and n_pd < 4:
                        obs_warnings.append(
                            f"混合効果集計フォールバック注記: ドナー数 D={n_pd} (< 4) では異質性分散 τ² の推定が不安定なため、"
                            "等重みドナー集団平均 (equal_donor_mean) を使用しました。"
                        )
                        resolved_donor_aggregation = "equal_donor_mean"

                    design_residual_df = df_da
                    exchangeable_allocations_allowed = True
                    independent_units_summary = (
                        f"対応 {n_pd}単位 (df={df_da})"
                        if (n_obs == n_eff_p and n_eff_p == n_da_tot)
                        else f"ドナー集団等重み {n_pd}人・試料{n_eff_p}件・測定{n_obs}件 (df={df_da})"
                    )
                    equivariant_rep_design = {
                        "kind": "paired_units_joint",
                        "eff_profiles": eff_donor_cells,
                        "n_eff_c": n_pd,
                        "eff_units": eff_u_da,
                        "bio_batch_int": donor_batch_int_da,
                        "q0_cols": q0_da,
                        "df_res": df_da,
                        "obs_trt_idxs": obs_trt_da,
                        "w_tot": w_tot_da,
                        "donor_aggregation": resolved_donor_aggregation,
                        "paired_donor_order": list(paired_donor_order),
                        "per_donor_raw_lfc_by_donor": per_donor_raw_lfc_by_donor,
                        "within_donor_var_by_gene": within_donor_var_by_gene,
                    }
                    # Re-fit the active donor estimator (`equal_donor_mean` or `random_effects_dl`) for each LODO subset
                    if n_pd >= 3:
                        for drop_i, uk_drop in enumerate(paired_donor_order):
                            keep_idxs = [d_j for d_j in range(n_pd) if d_j != drop_i]
                            d_sub_cnt = len(keep_idxs)
                            sub_map: dict[str, float] = {}
                            for g in common_genes:
                                d_sub_vals = [per_donor_raw_lfc_by_donor[paired_donor_order[d_j]][g] for d_j in keep_idxs]
                                if resolved_donor_aggregation == "random_effects_dl" and g in per_donor_within_ss_df_by_gene:
                                    ss_df_g = per_donor_within_ss_df_by_gene[g]
                                    ss_sub = math.fsum(ss_df_g[d_j][0] for d_j in keep_idxs)
                                    df_sub = sum(ss_df_g[d_j][1] for d_j in keep_idxs)
                                    if df_sub >= 1:
                                        s2_w_sub = max(1e-6, ss_sub / float(df_sub))
                                        v_ws_sub = [s2_w_sub * ss_df_g[d_j][2] for d_j in keep_idxs]
                                        w_fe_s = [1.0 / max(1e-6, vw) for vw in v_ws_sub]
                                        sw_fe_s = math.fsum(w_fe_s)
                                        mu_fe_s = math.fsum(w_fe_s[k] * d_sub_vals[k] for k in range(d_sub_cnt)) / max(1e-12, sw_fe_s)
                                        q_het_s = math.fsum(w_fe_s[k] * ((d_sub_vals[k] - mu_fe_s) ** 2) for k in range(d_sub_cnt))
                                        c_dl_s = max(1e-9, sw_fe_s - (math.fsum(w * w for w in w_fe_s) / max(1e-12, sw_fe_s)))
                                        tau_sq_s = max(0.0, (q_het_s - float(d_sub_cnt - 1)) / c_dl_s)
                                        w_re_s = [1.0 / max(1e-6, v_ws_sub[k] + tau_sq_s) for k in range(d_sub_cnt)]
                                        sw_re_s = math.fsum(w_re_s)
                                        sub_map[g] = math.fsum(w_re_s[k] * d_sub_vals[k] for k in range(d_sub_cnt)) / max(1e-12, sw_re_s)
                                    else:
                                        sub_map[g] = math.fsum(d_sub_vals) / float(d_sub_cnt)
                                else:
                                    sub_map[g] = math.fsum(d_sub_vals) / float(d_sub_cnt)
                            lodo_raw_lfc_by_dropped_donor[uk_drop] = sub_map
            else:
                # Explicitly requested "treated_biosample_mean" (weights each treated biosample equally within donor+batch OLS)
                resolved_donor_aggregation = "biosample_precision_weighted"
                df_p, w_tot_p = _apply_joint_ols_to_effective_cells(
                    eff_profiles_p,
                    obs_trt_p,
                    q0_p,
                    estimable_label="estimable_paired_biological_units",
                    zero_df_label="pseudoreplicated_single_paired_unit",
                )
                design_residual_df = df_p
                exchangeable_allocations_allowed = True
                independent_units_summary = (
                    f"処置試料平均・対応ドナー{len(paired_donor_order)}人・試料{n_eff_p}件 (df={df_p})"
                )
                if has_multi_biosample_donor:
                    obs_warnings.insert(
                        0,
                        "推定量注記 [treated_biosample_mean]: 独立処置試料数で重み付けした平均効果を算出しています。"
                        "採取試料数が多い特定ドナーの寄与が大きくなるため、ドナー集団への一般化には estimandMode='donor_population_mean' を推奨します。",
                    )
                if len(paired_donor_order) >= 3:
                    for uk_drop in paired_donor_order:
                        keep_c_idxs = [i for i in range(n_eff_p) if eff_u_p[i] != uk_drop]
                        n_sub_p = len(keep_c_idxs)
                        if n_sub_p >= 2:
                            u_sub_list = list(dict.fromkeys(eff_u_p[i] for i in keep_c_idxs))
                            x0_sub_p: list[list[float]] = [
                                [1.0 if eff_u_p[keep_c_idxs[k]] == uk_s else 0.0 for k in range(n_sub_p)]
                                for uk_s in u_sub_list
                            ]
                            if blocks_supplied and bio_batch_comp:
                                for b_j in range(len(uniq_b_p)):
                                    x0_sub_p.append([bio_batch_comp[keep_c_idxs[k]][b_j] for k in range(n_sub_p)])
                            q0_sub_p = _orthonormal_basis_from_columns(x0_sub_p, n_sub_p)
                            t_sub_p = [1.0 if keep_c_idxs[k] >= n_ec else 0.0 for k in range(n_sub_p)]
                            tt_sub_p, w_sub_p = _project_orth_to_q0(t_sub_p, q0_sub_p, n_sub_p)
                            if w_sub_p > 1e-9:
                                lodo_raw_lfc_by_dropped_donor[uk_drop] = {
                                    g: math.fsum(tt_sub_p[k] * eff_profiles_p[keep_c_idxs[k]][g] for k in range(n_sub_p)) / w_sub_p
                                    for g in common_genes
                                }
                equivariant_rep_design = {
                    "kind": "paired_units_joint",
                    "eff_profiles": eff_profiles_p,
                    "n_eff_c": n_ec,
                    "eff_units": eff_u_p,
                    "bio_batch_int": bio_batch_int,
                    "q0_cols": q0_p,
                    "df_res": df_p,
                    "obs_trt_idxs": obs_trt_p,
                    "w_tot": w_tot_p,
                }
        elif biological_unit_summary is not None and biological_unit_summary["nestedWithinTreatment"]:
            c_u_order = list(dict.fromkeys(ctrl_units or []))
            t_u_order = list(dict.fromkeys(trt_units or []))
            u_c = len(c_u_order)
            u_t = len(t_u_order)
            all_u_order = c_u_order + t_u_order

            # Determine whether each distinct biological unit resides in a single block across >=2 blocks
            # (e.g., 3 batches each containing 1 control person + 1 treated person with unique IDs U1..U6)
            unit_block_sets: dict[str, set[str]] = {uk: set() for uk in all_u_order}
            if blocks_supplied and ctrl_blocks is not None and trt_blocks is not None:
                for i_s, uk in enumerate(ctrl_units or []):
                    unit_block_sets[uk].add(ctrl_blocks[i_s])
                for i_s, uk in enumerate(trt_units or []):
                    unit_block_sets[uk].add(trt_blocks[i_s])
            units_strictly_within_blocks = bool(
                blocks_supplied
                and all(len(bset) == 1 for bset in unit_block_sets.values())
                and len({next(iter(bset)) for bset in unit_block_sets.values()}) >= 2
            )

            if units_strictly_within_blocks:
                unit_ctrl_vecs_b: list[dict[str, float]] = [{} for _ in range(u_c)]
                unit_trt_vecs_b: list[dict[str, float]] = [{} for _ in range(u_t)]
                for g in common_genes:
                    yc = [r[g] for r in replicate_log_ctrl]
                    yt = [r[g] for r in replicate_log_trt]
                    for ui, uid in enumerate(c_u_order):
                        vs = [yc[i] for i, u in enumerate(ctrl_units or []) if u == uid]
                        unit_ctrl_vecs_b[ui][g] = math.fsum(vs) / max(1, len(vs))
                    for ui, uid in enumerate(t_u_order):
                        vs = [yt[i] for i, u in enumerate(trt_units or []) if u == uid]
                        unit_trt_vecs_b[ui][g] = math.fsum(vs) / max(1, len(vs))
                u_c_blks = [next(iter(unit_block_sets[uid])) for uid in c_u_order]
                u_t_blks = [next(iter(unit_block_sets[uid])) for uid in t_u_order]
                eff_u_profiles_b = unit_ctrl_vecs_b + unit_trt_vecs_b
                eff_u_blks = u_c_blks + u_t_blks
                n_u_tot = u_c + u_t
                uniq_ub = list(dict.fromkeys(eff_u_blks))
                x0_ub = [[1.0 if eff_u_blks[i] == bk else 0.0 for i in range(n_u_tot)] for bk in uniq_ub]
                q0_ub = _orthonormal_basis_from_columns(x0_ub, n_u_tot)
                obs_trt_ub = tuple(range(u_c, n_u_tot))
                _, w_chk_ub = _project_orth_to_q0([1.0 if i >= u_c else 0.0 for i in range(n_u_tot)], q0_ub, n_u_tot)
                if w_chk_ub <= 1e-9:
                    _flag_batch_confounded("単位・バッチ完全交絡 (推定不能, df=0)")
                else:
                    blk_specs_ub = _build_stratified_block_specs(eff_u_blks, u_c)
                    df_ub, w_tot_ub = _apply_joint_ols_to_effective_cells(
                        eff_u_profiles_b,
                        obs_trt_ub,
                        q0_ub,
                        estimable_label="estimable_block_stratified_biological_units",
                        zero_df_label="pseudoreplicated_single_unit_per_group",
                    )
                    design_residual_df = df_ub
                    exchangeable_allocations_allowed = bool(blk_specs_ub)
                    independent_units_summary = f"ブロック内独立単位 {len(blk_specs_ub)}組 (単位{u_c}対{u_t}, df={df_ub})"
                    equivariant_rep_design = {
                        "kind": "stratified_blocks",
                        "eff_profiles": eff_u_profiles_b,
                        "n_eff_c": u_c,
                        "blk_specs": blk_specs_ub,
                        "q0_cols": q0_ub,
                        "df_res": df_ub,
                        "obs_trt_idxs": obs_trt_ub,
                        "w_tot": w_tot_ub,
                    }
            else:
                # Biological units (clones/subjects) unblocked or measured repeatedly across shared passages:
                # Remove additive passage drift via label-invariant `~ 0 + unit + block` OLS before collapsing to units!
                n_u_tot = u_c + u_t
                df_unit = n_u_tot - 2
                design_residual_df = max(0, df_unit)
                independent_units_summary = f"独立単位 {u_c}対{u_t} (df={design_residual_df})"
                exchangeable_allocations_allowed = bool(u_c >= 1 and u_t >= 1 and n_u_tot >= 2)

                unit_ctrl_vecs: list[dict[str, float]] = [{} for _ in range(u_c)]
                unit_trt_vecs: list[dict[str, float]] = [{} for _ in range(u_t)]
                all_s_units = list(ctrl_units or []) + list(trt_units or [])
                u_sample_idxs = {uid: [i for i, u in enumerate(all_s_units) if u == uid] for uid in all_u_order}

                has_passage_adj = bool(shared_blocks and ctrl_blocks is not None and trt_blocks is not None and len(shared_blocks) >= 2)
                if has_passage_adj and ctrl_blocks is not None and trt_blocks is not None:
                    all_s_blks = list(ctrl_blocks) + list(trt_blocks)
                    uniq_p_blks = list(dict.fromkeys(all_s_blks))
                    b_ref = uniq_p_blks[0]
                    xb_cols: list[list[float]] = []
                    xb_tilde_cols: list[list[float]] = []
                    for bk in uniq_p_blks[1:]:
                        raw_col = [1.0 if all_s_blks[i] == bk else (-1.0 if all_s_blks[i] == b_ref else 0.0) for i in range(n_obs)]
                        tilde_col = list(raw_col)
                        for idxs_u in u_sample_idxs.values():
                            mu_c = math.fsum(raw_col[i] for i in idxs_u) / len(idxs_u)
                            for i in idxs_u:
                                tilde_col[i] -= mu_c
                        xb_cols.append(raw_col)
                        xb_tilde_cols.append(tilde_col)
                    nb_dim = len(xb_cols)
                    xtx_b = [
                        [
                            math.fsum(xb_tilde_cols[a][k] * xb_tilde_cols[b][k] for k in range(n_obs))
                            + (1e-12 if a == b else 0.0)
                            for b in range(nb_dim)
                        ]
                        for a in range(nb_dim)
                    ]
                else:
                    xb_cols = []
                    xb_tilde_cols = []
                    xtx_b = []

                for g in common_genes:
                    y_all_s = [r[g] for r in replicate_log_ctrl] + [r[g] for r in replicate_log_trt]
                    if xb_cols:
                        rhs_b = [math.fsum(xb_tilde_cols[a][k] * y_all_s[k] for k in range(n_obs)) for a in range(len(xb_cols))]
                        gamma_hat = _ec._solve_spd_linear_system_cholesky(xtx_b, rhs_b)
                        y_adj_s = [
                            y_all_s[k] - math.fsum(xb_cols[a][k] * gamma_hat[a] for a in range(len(xb_cols)))
                            for k in range(n_obs)
                        ]
                    else:
                        y_adj_s = y_all_s
                    for ui, uid in enumerate(c_u_order):
                        idxs_u = u_sample_idxs[uid]
                        unit_ctrl_vecs[ui][g] = math.fsum(y_adj_s[i] for i in idxs_u) / max(1, len(idxs_u))
                    for ui, uid in enumerate(t_u_order):
                        idxs_u = u_sample_idxs[uid]
                        unit_trt_vecs[ui][g] = math.fsum(y_adj_s[i] for i in idxs_u) / max(1, len(idxs_u))

                eff_u_profiles = unit_ctrl_vecs + unit_trt_vecs
                q0_u = [[1.0 / math.sqrt(n_u_tot)] * n_u_tot]
                obs_trt_u = tuple(range(u_c, n_u_tot))
                if df_unit < 1:
                    design_identifiability = "pseudoreplicated_single_unit_per_group"
                    population_inference_status = "pseudoreplicated_single_unit_per_group"
                    estimable_treatment_contrast = False
                    replicate_std_residuals = None
                    for g in common_genes:
                        obs_lfc[g] = unit_trt_vecs[0][g] - unit_ctrl_vecs[0][g]
                    obs_warnings.insert(
                        0,
                        f"単一独立単位注記 [{design_identifiability}]: 独立な生物学的単位（クローン/個体）数が "
                        f"Control={u_c}・Treatment={u_t}（残差自由度 df=0）のため、集団レベルの処置効果に対する解析的q値は推定不能 (NA/None) とし、"
                        "観測差とプロファイル内標的濃縮順位のみを返します。",
                    )
                else:
                    if u_c < 2 or u_t < 2:
                        est_lbl = "repeated_measures_single_biological_unit_in_group"
                        obs_warnings.insert(
                            0,
                            f"反復測定・生物学的単位注記 [{est_lbl}]: 独立な生物学的単位（クローン/個体）数が "
                            f"Control={u_c}・Treatment={u_t} であり、遺伝子型の交換可能性は継代ブロックではなく独立クローン単位に制約されます。",
                        )
                    elif biological_unit_summary["repeatedMeasuresDetected"]:
                        est_lbl = "estimable_nested_biological_units_repeated_measures"
                    else:
                        est_lbl = "estimable_two_group_independent"
                    _apply_joint_ols_to_effective_cells(
                        eff_u_profiles,
                        obs_trt_u,
                        q0_u,
                        estimable_label=est_lbl,
                        zero_df_label="pseudoreplicated_single_unit_per_group",
                    )
                equivariant_rep_design = {
                    "kind": "independent_units",
                    "eff_profiles": eff_u_profiles,
                    "u_c": u_c,
                    "u_t": u_t,
                    "q0_cols": q0_u,
                    "df_res": max(0, df_unit),
                    "obs_trt_idxs": obs_trt_u,
                    "shared_passage_blocks": shared_blocks,
                }
        elif blocks_supplied and ctrl_blocks is not None and trt_blocks is not None:
            eff_s_profiles = replicate_log_ctrl + replicate_log_trt
            eff_s_blks = list(ctrl_blocks) + list(trt_blocks)
            uniq_b_s = list(dict.fromkeys(eff_s_blks))
            x0_bs = [[1.0 if eff_s_blks[i] == bk else 0.0 for i in range(n_obs)] for bk in uniq_b_s]
            q0_bs = _orthonormal_basis_from_columns(x0_bs, n_obs)
            obs_trt_bs = tuple(range(n_c, n_obs))
            blk_specs_bs = _build_stratified_block_specs(eff_s_blks, n_c)
            df_bs, w_tot_bs = _apply_joint_ols_to_effective_cells(
                eff_s_profiles,
                obs_trt_bs,
                q0_bs,
                estimable_label="estimable_additive_block_treatment",
                zero_df_label="unestimable_insufficient_residual_df",
            )
            design_residual_df = df_bs
            exchangeable_allocations_allowed = bool(blk_specs_bs and w_tot_bs > 1e-9)
            independent_units_summary = f"共有ブロック {len(shared_blocks)}組 (df={df_bs})"
            equivariant_rep_design = {
                "kind": "stratified_blocks",
                "eff_profiles": eff_s_profiles,
                "n_eff_c": n_c,
                "blk_specs": blk_specs_bs,
                "q0_cols": q0_bs,
                "df_res": df_bs,
                "obs_trt_idxs": obs_trt_bs,
                "w_tot": w_tot_bs,
            }
        else:
            eff_unblk = replicate_log_ctrl + replicate_log_trt
            q0_unblk = [[1.0 / math.sqrt(n_obs)] * n_obs]
            obs_trt_unblk = tuple(range(n_c, n_obs))
            df_raw_pool = n_obs - 2
            design_residual_df = max(0, df_raw_pool)
            independent_units_summary = f"独立反復 {n_c}対{n_t} (df={design_residual_df})"
            exchangeable_allocations_allowed = bool(n_c >= 1 and n_t >= 1 and n_obs >= 2)
            if df_raw_pool < 1:
                design_identifiability = "pseudoreplicated_single_unit_per_group"
                population_inference_status = "pseudoreplicated_single_unit_per_group"
                estimable_treatment_contrast = False
                replicate_std_residuals = None
                for g in common_genes:
                    obs_lfc[g] = (sum(r[g] for r in replicate_log_trt) / n_t) - (sum(r[g] for r in replicate_log_ctrl) / n_c)
                obs_warnings.insert(
                    0,
                    f"単一反復注記 [{design_identifiability}]: 各群1試料（df=0）のため集団レベルの処置効果に対する解析的q値は推定不能 (NA/None) とし、"
                    "観測差とプロファイル内標的濃縮順位のみを返します。",
                )
            else:
                _apply_joint_ols_to_effective_cells(
                    eff_unblk,
                    obs_trt_unblk,
                    q0_unblk,
                    estimable_label="estimable_two_group_independent",
                    zero_df_label="pseudoreplicated_single_unit_per_group",
                )
            equivariant_rep_design = {
                "kind": "independent_units",
                "eff_profiles": eff_unblk,
                "u_c": n_c,
                "u_t": n_t,
                "q0_cols": q0_unblk,
                "df_res": max(0, df_raw_pool),
                "obs_trt_idxs": obs_trt_unblk,
                "shared_passage_blocks": [],
            }
    elif direct_lfc_override is not None:
        obs_lfc = {g: float(direct_lfc_override[g]) for g in common_genes}
        n_valid_se = sum(1 for g in common_genes if g in obs_se_by_gene and obs_se_by_gene[g] > 0.0)
        if n_valid_se >= min(5, len(common_genes)):
            design_identifiability = "summary_effect_size_with_se"
            population_inference_status = "estimable_from_summary_se_conditional_on_rho"
            estimable_treatment_contrast = True
            independent_units_summary = f"要約統計表 (log2FC+SE, 仮定相関 ρ={assumed_inter_gene_corr})"
        else:
            obs_se_by_gene = {}
            design_identifiability = "single_table_profile_enrichment_only"
            population_inference_status = "unestimable_without_replicates_or_se"
            estimable_treatment_contrast = False
            independent_units_summary = "要約log2FCのみ (SEなし・プロファイル内濃縮順位)"
            obs_warnings.insert(
                0,
                "単一プロファイル注記 [unestimable_without_replicates_or_se]: 反復行列も標準誤差 (SE) もないため、"
                "観測プロファイル内の標的濃縮順位 (enrichment_rank / within_profile_enrichment_q_value) のみを算出し、"
                "集団レベルの有意性 (analytic_q_value / is_significant) は評価不能 (None / False) とします。",
            )
    else:
        obs_lfc = {
            g: math.log2((obs_tpm[g] + 0.5) / (control_measured_tpm[g] + 0.5))
            for g in common_genes
        }
        n_valid_se = sum(1 for g in common_genes if g in obs_se_by_gene and obs_se_by_gene[g] > 0.0)
        if n_valid_se >= min(5, len(common_genes)):
            design_identifiability = "summary_effect_size_with_se"
            population_inference_status = "estimable_from_summary_se_conditional_on_rho"
            estimable_treatment_contrast = True
            independent_units_summary = f"TPM+SE要約表 (仮定相関 ρ={assumed_inter_gene_corr})"
        else:
            obs_se_by_gene = {}
            design_identifiability = "single_table_profile_enrichment_only"
            population_inference_status = "unestimable_without_replicates_or_se"
            estimable_treatment_contrast = False
            independent_units_summary = "単一表 (反復・SEなし・プロファイル内濃縮順位)"
            obs_warnings.insert(
                0,
                "単一プロファイル注記 [unestimable_without_replicates_or_se]: 生物学的反復も標準誤差 (SE) もない入力のため、"
                "観測プロファイル内の標的濃縮順位 (enrichment_rank / within_profile_enrichment_q_value) のみを算出し、"
                "試料・集団レベルの有意性 (analytic_q_value / is_significant) は評価不能 (None / False) とします。",
            )

    # Inverse-total-variance relative target weights tau_g in [0.25, 2.5] strictly on SE-observed genes (NEVER impute missing SEs!);
    # within-profile enrichment uses uniform tau=1.0 whenever SE coverage is partial (<100%) so partial SEs never distort profile rank!
    valid_obs_se_by_gene: dict[str, float] = {
        g: float(obs_se_by_gene[g])
        for g in common_genes
        if g in obs_se_by_gene and math.isfinite(float(obs_se_by_gene[g])) and float(obs_se_by_gene[g]) > 0.0
    }
    obs_se_by_gene = dict(valid_obs_se_by_gene)
    precision_tau: dict[str, float] = {}
    enrich_tau: dict[str, float] = {}
    if valid_obs_se_by_gene:
        pos_ses = list(valid_obs_se_by_gene.values())
        med_se = max(1e-6, _ec._median_float(pos_ses))
        se_lfc_vals = [obs_lfc[g] for g in common_genes if g in valid_obs_se_by_gene]
        mu_tmp = math.fsum(se_lfc_vals) / max(1, len(se_lfc_vals))
        emp_var_tmp = (
            math.fsum((v - mu_tmp) ** 2 for v in se_lfc_vals) / max(1, len(se_lfc_vals) - 1)
            if len(se_lfc_vals) >= 2
            else 0.04
        )
        prior_bio_var = max(0.04, emp_var_tmp - med_se * med_se)
        ref_scale = math.sqrt(prior_bio_var + med_se * med_se)
        for g, se_g in valid_obs_se_by_gene.items():
            tau = ref_scale / math.sqrt(prior_bio_var + se_g * se_g)
            precision_tau[g] = max(0.25, min(2.5, tau))
        complete_se_coverage = len(valid_obs_se_by_gene) == len(common_genes)
        for g in common_genes:
            enrich_tau[g] = precision_tau[g] if complete_se_coverage else 1.0
    else:
        for g in common_genes:
            enrich_tau[g] = 1.0

    total_base = sum(v for v in base_weights.values() if v > 0) or 1.0
    has_prov = _ec._target_prediction_has_provenance(conn)
    utr_usage_mode = _ec.determine_utr_usage_mode(
        conn,
        gene_isoform_ratios=merged_iso_ratios,
        utr_isoform_profiles=merged_utr_profiles,
        site_isoform_ratios=merged_site_ratios,
    )
    _ec.check_cooperative_cancel()
    rev_db_hash = str(site_bundle.get("dbContentHash") or "")
    rev_cache_key = (rev_db_hash, bool(has_prov)) if rev_db_hash else None
    cached_rev_tables = None
    if rev_cache_key is not None:
        with _ec._REVERSE_PRED_CACHE_LOCK:
            cached_rev_tables = _ec._REVERSE_PRED_CACHE.get(rev_cache_key)
    if cached_rev_tables is not None:
        family_to_members = {k_fm: list(v_fm) for k_fm, v_fm in cached_rev_tables[0].items()}
        pred_rows: list[Any] = cached_rev_tables[1]
    else:
        fam_rows = conn.execute(
            """
            SELECT m.targetscan_family, m.canonical_name
            FROM targetscan_family_member m
            WHERE m.canonical_name GLOB 'hsa-*'
            ORDER BY m.targetscan_family, m.canonical_name
            """
        ).fetchall()
        family_to_members = {}
        for f_row in fam_rows:
            family_to_members.setdefault(str(f_row[0]), []).append(str(f_row[1]))
        prov_col = ", representative_transcript_id, site_type_summary, utr_span, mean_isoform_ratio" if has_prov else ""
        raw_pred_rows = conn.execute(
            f"""
            SELECT targetscan_family, gene_symbol, context_score, weighted_context_score, site_count{prov_col}
            FROM target_prediction
            """
        ).fetchall()
        pred_rows = [
            {
                "targetscan_family": str(r[0]),
                "gene_symbol": str(r[1]),
                "context_score": r[2],
                "weighted_context_score": r[3],
                "site_count": r[4],
                **(
                    {
                        "representative_transcript_id": r[5],
                        "site_type_summary": r[6],
                        "utr_span": r[7],
                        "mean_isoform_ratio": r[8],
                    }
                    if has_prov
                    else {}
                ),
            }
            for r in raw_pred_rows
        ]
        if rev_cache_key is not None:
            with _ec._REVERSE_PRED_CACHE_LOCK:
                if len(_ec._REVERSE_PRED_CACHE) >= 4:
                    _ec._REVERSE_PRED_CACHE.clear()
                _ec._REVERSE_PRED_CACHE[rev_cache_key] = (
                    {k_fm: list(v_fm) for k_fm, v_fm in family_to_members.items()},
                    pred_rows,
                )

    common_set = set(common_genes)

    fam_dominant_guide: dict[str, str | None] = {}
    for fk_d, mems_d in family_to_members.items():
        pos_mems_d = [m_d for m_d in mems_d if base_weights.get(m_d, 0.0) > 0.0]
        if pos_mems_d:
            fam_dominant_guide[fk_d] = max(pos_mems_d, key=lambda m_d: (base_weights.get(m_d, 0.0), -len(m_d), m_d))
        elif len(mems_d) == 1:
            fam_dominant_guide[fk_d] = mems_d[0]
        else:
            fam_dominant_guide[fk_d] = None

    rev_custom_fasta_recs_by_fam_gene: dict[tuple[str, str], list[tuple[Any, ...]]] = {}
    if merged_utr_profiles:
        rev_utr_meta: dict[str, dict[str, Any]] = {}
        for gk_u, el_u in merged_utr_profiles.items():
            cls_objs_u = [dict(e_u, classIndex=i_u) for i_u, e_u in enumerate(el_u)]
            if any(str(e_u.get("sequence") or "").strip() for e_u in cls_objs_u):
                rev_utr_meta[gk_u] = {"classObjects": cls_objs_u}
        _ec._annotate_verified_db_sites_on_utr_profiles(conn, site_bundle, merged_utr_profiles, rev_utr_meta)
        # S-03 / P2-02: Scan custom FASTA UTR profiles across ALL candidate guides in multi-member families when unexpressed at baseline,
        # and merge de novo FASTA sites with existing DB sites (never discarding de novo sites on DB-annotated genes like PTEN!).
        if rev_utr_meta:
            for fk_scan, dom_g_scan in sorted(fam_dominant_guide.items()):
                guides_to_scan = [dom_g_scan] if dom_g_scan else list(family_to_members.get(fk_scan) or ())
                if not guides_to_scan:
                    continue
                best_fasta_by_site: dict[tuple[str, str, int, int, str], tuple[Any, ...]] = {}
                for g_scan in guides_to_scan:
                    if not g_scan:
                        continue
                    _sc_cands, sc_site_tuples = _ec._auto_scan_utr_profiles_for_guide(
                        conn,
                        site_bundle,
                        g_scan,
                        merged_utr_profiles,
                        common_set,
                        gene_isoform_ratios=merged_iso_ratios,
                        masked_site_keys=rev_masked_sites_opt,
                        physical_site_affinity_overrides=rev_aff_overrides,
                    )
                    for gn_sc, tx_sc, us_sc, ue_sc, stype_sc, ucs_sc, dair_sc, ka_sc in sc_site_tuples:
                        if gn_sc not in common_set or int(us_sc) <= 0 or int(ue_sc) < int(us_sc):
                            continue
                        ka_f = max(1e-6, float(ka_sc))
                        wcs_f = _ec.compute_weighted_cs_from_air(float(ucs_sc), float(dair_sc))
                        ln_kd_f = -math.log(ka_f)
                        rec_tup = (
                            gn_sc,
                            str(tx_sc or ""),
                            int(us_sc),
                            int(ue_sc),
                            str(stype_sc),
                            float(ucs_sc),
                            wcs_f,
                            float(dair_sc),
                            ka_f,
                            ln_kd_f,
                        )
                        dedup_k = (gn_sc, str(tx_sc or "").split(".", 1)[0], int(us_sc), int(ue_sc), str(stype_sc))
                        prev_t = best_fasta_by_site.get(dedup_k)
                        if prev_t is None or ka_f > float(prev_t[8]):
                            best_fasta_by_site[dedup_k] = rec_tup
                for rec_tup in best_fasta_by_site.values():
                    rev_custom_fasta_recs_by_fam_gene.setdefault((fk_scan, str(rec_tup[0])), []).append(rec_tup)

    filtered_pred_rows: list[Any] = [prow for prow in pred_rows if str(prow["gene_symbol"]) in common_set]
    if rev_custom_fasta_recs_by_fam_gene:
        existing_fg_rev = {(str(prow["targetscan_family"]), str(prow["gene_symbol"])) for prow in filtered_pred_rows}
        for (fk_cf, gn_cf), cf_recs in sorted(rev_custom_fasta_recs_by_fam_gene.items()):
            if (fk_cf, gn_cf) in existing_fg_rev:
                continue
            sum_cs_cf = math.fsum(float(r_c[5]) for r_c in cf_recs)
            sum_wcs_cf = math.fsum(float(r_c[6]) for r_c in cf_recs)
            mean_air_cf = math.fsum(float(r_c[7]) for r_c in cf_recs) / float(len(cf_recs))
            filtered_pred_rows.append(
                {
                    "targetscan_family": fk_cf,
                    "gene_symbol": gn_cf,
                    "context_score": sum_cs_cf,
                    "weighted_context_score": sum_wcs_cf,
                    "site_count": len(cf_recs),
                    "representative_transcript_id": str(cf_recs[0][1] or ""),
                    "site_type_summary": ";".join(sorted({str(r_c[4]) for r_c in cf_recs})),
                    "utr_span": ";".join(f"{int(r_c[2])}-{int(r_c[3])}" for r_c in cf_recs[:8]),
                    "mean_isoform_ratio": mean_air_cf,
                }
            )
    by_fam_gene_sites = site_bundle.get("by_family_gene", {}) if site_bundle["has_sites"] else {}
    if site_bundle["has_sites"] and site_bundle.get("has_guide_sites"):
        seen_fam_genes_rev = {(str(prow["targetscan_family"]), str(prow["gene_symbol"])) for prow in filtered_pred_rows}
        by_guide_all_rev = site_bundle.get("by_guide", {})
        for fk_g, dom_g in fam_dominant_guide.items():
            if not dom_g:
                continue
            g_recs_dom = by_guide_all_rev.get(dom_g)
            if not g_recs_dom:
                continue
            by_gn_dom: dict[str, list[tuple[Any, ...]]] = {}
            for rec_dom in g_recs_dom:
                gn_dom = str(rec_dom[0])
                if gn_dom in common_set and (fk_g, gn_dom) not in seen_fam_genes_rev:
                    by_gn_dom.setdefault(gn_dom, []).append(rec_dom)
            for gn_dom, recs_gn_dom in sorted(by_gn_dom.items()):
                tx_set_dom = {str(r_d[1] or "").strip() for r_d in recs_gn_dom if str(r_d[1] or "").strip()}
                if len(tx_set_dom) > 1:
                    tx_w_dom: dict[str, float] = {}
                    for r_d in recs_gn_dom:
                        tk_d = str(r_d[1] or "").strip()
                        if tk_d:
                            tx_w_dom[tk_d] = tx_w_dom.get(tk_d, 0.0) + float(r_d[6])
                    best_tx_dom = min(tx_w_dom, key=lambda k_x: (tx_w_dom[k_x], k_x))
                    recs_tx_dom = [r_d for r_d in recs_gn_dom if str(r_d[1] or "").strip() in {"", best_tx_dom}]
                else:
                    recs_tx_dom = recs_gn_dom
                sum_cs_dom = math.fsum(float(r_d[5]) for r_d in recs_tx_dom)
                sum_wcs_dom = math.fsum(float(r_d[6]) for r_d in recs_tx_dom)
                abs_cs_dom = math.fsum(abs(float(r_d[5])) for r_d in recs_tx_dom)
                mean_air_dom = (
                    math.fsum(abs(float(r_d[5])) * float(r_d[7]) for r_d in recs_tx_dom) / abs_cs_dom
                    if abs_cs_dom > 1e-12
                    else sum(float(r_d[7]) for r_d in recs_tx_dom) / float(max(1, len(recs_tx_dom)))
                )
                seen_fam_genes_rev.add((fk_g, gn_dom))
                filtered_pred_rows.append(
                    {
                        "targetscan_family": fk_g,
                        "gene_symbol": gn_dom,
                        "context_score": sum_cs_dom,
                        "weighted_context_score": sum_wcs_dom,
                        "site_count": len(recs_tx_dom),
                        "representative_transcript_id": str(recs_tx_dom[0][1] or ""),
                        "site_type_summary": ";".join(sorted({str(r_d[4]) for r_d in recs_tx_dom})),
                        "utr_span": ";".join(f"{int(r_d[2])}-{int(r_d[3])}" for r_d in recs_tx_dom[:8] if int(r_d[3]) > 0),
                        "mean_isoform_ratio": mean_air_dom,
                    }
                )

    # Enumerate unique exchangeable treatment index tuples preserving both biological unit and block structure
    raw_req_perms = int(payload.get("permutationCount") or 0)
    effective_req_perms = raw_req_perms if raw_req_perms > 0 else 255
    raw_perm_seed = payload.get("permutationSeed")
    if raw_perm_seed is not None and str(raw_perm_seed).strip() != "":
        perm_seed_int = int(raw_perm_seed) % (_ec.MAX_RANDOM_SEED + 1)
    else:
        perm_seed_int = _ec.stable_seed(
            "reverse_mirage_perm_v17",
            int(state.get("randomSeed", 42)),
            len(replicate_log_ctrl) if replicate_log_ctrl is not None else 0,
            len(replicate_log_trt) if replicate_log_trt is not None else 0,
            len(common_genes),
            independent_units_summary,
        )
    perm_trt_index_tuples: list[tuple[int, ...]] = []
    permutation_design_summary: dict[str, Any] = {
        "mode": "none_single_table" if estimable_treatment_contrast else design_identifiability,
        "designIdentifiability": design_identifiability,
        "estimableTreatmentContrast": estimable_treatment_contrast,
        "residualDegreesOfFreedom": design_residual_df,
        "independentUnitsSummary": independent_units_summary,
        "biologicalUnitSummary": biological_unit_summary,
        "permutationSeed": perm_seed_int,
        "requestedPermutations": raw_req_perms if raw_req_perms > 0 else 0,
        "totalDistinctExchangeableAllocations": 1,
        "distinctAllocationsEvaluated": 1,
        "nonIdentityPermutationsEvaluated": 0,
        "directionalHypothesesTested": None,
        "minAchievablePermutationP": None,
        "minSingleDriverAchievablePermutationQ": None,
        "singleHypothesisP005Achievable": False,
        "permAlpha005Attainable": False,
        "fdrResolutionSufficient": False,
    }
    if (
        replicate_log_ctrl is not None
        and replicate_log_trt is not None
        and exchangeable_allocations_allowed
        and equivariant_rep_design is not None
    ):
        max_non_id = min(_ec.MAX_REVERSE_PERMUTATIONS, effective_req_perms)
        rng_perm = random.Random(perm_seed_int)
        rep_kind = str(equivariant_rep_design["kind"])

        if rep_kind == "paired_units_joint":
            n_ec_p = int(equivariant_rep_design["n_eff_c"])
            eff_u_p = list(equivariant_rep_design["eff_units"])
            bio_b_int_opt: list[tuple[int, ...]] | None = equivariant_rep_design.get("bio_batch_int")
            obs_trt_p = tuple(equivariant_rep_design["obs_trt_idxs"])

            donor_specs: list[tuple[list[int], int, tuple[int, ...]]] = []
            fixed_trt_idxs: list[int] = []
            raw_prod_cnt = 1
            all_pairs_p = True
            for uk in list(dict.fromkeys(eff_u_p)):
                c_u_i = [i for i in range(n_ec_p) if eff_u_p[i] == uk]
                t_u_i = [i for i in range(n_ec_p, len(eff_u_p)) if eff_u_p[i] == uk]
                if c_u_i and t_u_i:
                    pool_u = c_u_i + t_u_i
                    nt_u = len(t_u_i)
                    if len(c_u_i) != 1 or nt_u != 1:
                        all_pairs_p = False
                    donor_specs.append((pool_u, nt_u, tuple(t_u_i)))
                    raw_prod_cnt *= math.comb(len(pool_u), nt_u)
                elif t_u_i:
                    fixed_trt_idxs.extend(t_u_i)

            if donor_specs and raw_prod_cnt >= 2:
                # Exact forward subset-sum DP over donor batch-shift vectors `delta_d = b(trt_choice) - b(obs_trt)`
                # followed by exact enumeration or exact uniform sampling without replacement via backward DP traceback!
                n_donors_dp = len(donor_specs)
                b_dim = len(bio_b_int_opt[0]) if (bio_b_int_opt is not None and bio_b_int_opt) else 1
                zero_st = (0,) * b_dim
                choices_by_delta: list[dict[tuple[int, ...], list[tuple[int, ...]]]] = []
                for pool_u, nt_u, obs_ch_u in donor_specs:
                    ch_list_u = [
                        tuple(pool_u[k] for k in comb)
                        for comb in itertools.combinations(range(len(pool_u)), nt_u)
                    ]
                    delta_map_u: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
                    if bio_b_int_opt is not None:
                        obs_bv = [sum(bio_b_int_opt[idx_s][b_k] for idx_s in obs_ch_u) for b_k in range(b_dim)]
                        for ch_u in ch_list_u:
                            d_vec = tuple(
                                sum(bio_b_int_opt[idx_s][b_k] for idx_s in ch_u) - obs_bv[b_k]
                                for b_k in range(b_dim)
                            )
                            delta_map_u.setdefault(d_vec, []).append(ch_u)
                    else:
                        delta_map_u[zero_st] = ch_list_u
                    choices_by_delta.append(delta_map_u)

                dp_layers: list[dict[tuple[int, ...], int]] = [{zero_st: 1}]
                for d_idx in range(n_donors_dp):
                    cur_layer = dp_layers[d_idx]
                    nxt_layer: dict[tuple[int, ...], int] = {}
                    dmap_cur = choices_by_delta[d_idx]
                    for st_vec, ways_cnt in cur_layer.items():
                        for d_vec, c_list in dmap_cur.items():
                            nxt_st = tuple(st_vec[b_k] + d_vec[b_k] for b_k in range(b_dim))
                            nxt_layer[nxt_st] = nxt_layer.get(nxt_st, 0) + ways_cnt * len(c_list)
                    dp_layers.append(nxt_layer)

                total_distinct = int(dp_layers[n_donors_dp].get(zero_st, 0))
                if total_distinct >= 2:
                    if (total_distinct - 1) <= max_non_id:
                        valid_non_id: list[tuple[int, ...]] = []

                        def _enum_dp_backtrack(d_pos: int, target_st: tuple[int, ...], acc_idxs: list[int]) -> None:
                            if d_pos == 0:
                                if target_st == zero_st:
                                    cand_tup = tuple(sorted(fixed_trt_idxs + acc_idxs))
                                    if cand_tup != obs_trt_p:
                                        valid_non_id.append(cand_tup)
                                return
                            prev_layer = dp_layers[d_pos - 1]
                            for d_vec, c_list in choices_by_delta[d_pos - 1].items():
                                prev_st = tuple(target_st[b_k] - d_vec[b_k] for b_k in range(b_dim))
                                if prev_layer.get(prev_st, 0) > 0:
                                    for ch_u in c_list:
                                        _enum_dp_backtrack(d_pos - 1, prev_st, acc_idxs + list(ch_u))

                        _enum_dp_backtrack(n_donors_dp, zero_st, [])
                        perm_trt_index_tuples = valid_non_id
                        perm_mode_str = (
                            "exact_block_sign_flip_enumeration"
                            if all_pairs_p
                            else "exact_stratified_within_block_enumeration"
                        )
                    else:
                        seen_p: set[tuple[int, ...]] = {obs_trt_p}
                        attempts = 0
                        while len(perm_trt_index_tuples) < max_non_id and attempts < max_non_id * 25:
                            attempts += 1
                            cur_st = zero_st
                            picked = list(fixed_trt_idxs)
                            for d_pos in range(n_donors_dp, 0, -1):
                                tot_ways_here = dp_layers[d_pos][cur_st]
                                r_draw = rng_perm.randrange(tot_ways_here)
                                prev_layer = dp_layers[d_pos - 1]
                                acc_w = 0
                                chosen_prev = cur_st
                                chosen_list: list[tuple[int, ...]] = []
                                for d_vec, c_list in choices_by_delta[d_pos - 1].items():
                                    prev_st = tuple(cur_st[b_k] - d_vec[b_k] for b_k in range(b_dim))
                                    w_prev = prev_layer.get(prev_st, 0)
                                    if w_prev <= 0:
                                        continue
                                    acc_w += w_prev * len(c_list)
                                    if r_draw < acc_w:
                                        chosen_prev = prev_st
                                        chosen_list = c_list
                                        break
                                ch_sel = chosen_list[rng_perm.randrange(len(chosen_list))]
                                picked.extend(ch_sel)
                                cur_st = chosen_prev
                            cand_t = tuple(sorted(picked))
                            if cand_t not in seen_p:
                                seen_p.add(cand_t)
                                perm_trt_index_tuples.append(cand_t)
                        perm_mode_str = (
                            "unique_block_sign_flip_monte_carlo"
                            if all_pairs_p
                            else "unique_stratified_within_block_monte_carlo"
                        )

                    eval_allocs = len(perm_trt_index_tuples) + 1
                    permutation_design_summary = {
                        "mode": perm_mode_str,
                        "designIdentifiability": design_identifiability,
                        "estimableTreatmentContrast": estimable_treatment_contrast,
                        "residualDegreesOfFreedom": design_residual_df,
                        "independentUnitsSummary": independent_units_summary,
                        "biologicalUnitSummary": biological_unit_summary,
                        "permutationSeed": perm_seed_int,
                        "requestedPermutations": effective_req_perms,
                        "totalDistinctExchangeableAllocations": total_distinct,
                        "distinctAllocationsEvaluated": eval_allocs,
                        "nonIdentityPermutationsEvaluated": len(perm_trt_index_tuples),
                        "minAchievablePermutationP": round(1.0 / float(eval_allocs), 6),
                        "fdrResolutionSufficient": False,
                    }
        elif rep_kind == "stratified_blocks":
            blk_specs_p: list[dict[str, Any]] = equivariant_rep_design["blk_specs"]
            obs_trt_s = tuple(equivariant_rep_design["obs_trt_idxs"])
            total_distinct = 1
            per_blk_comb_lists: list[list[tuple[int, ...]]] = []
            obs_cfg_tuple_list: list[tuple[int, ...]] = []
            all_balanced_pairs = True
            for bsp in blk_specs_p:
                ncb = int(bsp["ncb"])
                ntb = int(bsp["ntb"])
                nb = ncb + ntb
                if ncb != 1 or ntb != 1:
                    all_balanced_pairs = False
                total_distinct *= math.comb(nb, ntb)
                obs_cfg_tuple_list.append(tuple(range(ncb, nb)))
                if total_distinct <= max_non_id + 1:
                    per_blk_comb_lists.append(list(itertools.combinations(range(nb), ntb)))

            obs_cfg_key = tuple(obs_cfg_tuple_list)
            strat_configs: list[tuple[tuple[int, ...], ...]] = []
            if total_distinct >= 2:
                if (total_distinct - 1) <= max_non_id and len(per_blk_comb_lists) == len(blk_specs_p):
                    for cfg_prod in itertools.product(*per_blk_comb_lists):
                        if cfg_prod != obs_cfg_key:
                            strat_configs.append(cfg_prod)
                    perm_mode_str = (
                        "exact_block_sign_flip_enumeration"
                        if all_balanced_pairs
                        else "exact_stratified_within_block_enumeration"
                    )
                else:
                    seen_strat: set[tuple[tuple[int, ...], ...]] = {obs_cfg_key}
                    attempts = 0
                    while len(strat_configs) < max_non_id and attempts < max_non_id * 16:
                        attempts += 1
                        cand_cfg = tuple(
                            tuple(sorted(rng_perm.sample(range(int(bsp["ncb"]) + int(bsp["ntb"])), int(bsp["ntb"]))))
                            for bsp in blk_specs_p
                        )
                        if cand_cfg not in seen_strat:
                            seen_strat.add(cand_cfg)
                            strat_configs.append(cand_cfg)
                    perm_mode_str = (
                        "unique_block_sign_flip_monte_carlo"
                        if all_balanced_pairs
                        else "unique_stratified_within_block_monte_carlo"
                    )

                shared_pool_union = {idx_p for bsp in blk_specs_p for idx_p in bsp["pool_idxs"]}
                fixed_outside_trt = [idx_o for idx_o in obs_trt_s if idx_o not in shared_pool_union]
                for scfg in strat_configs:
                    picked_s = list(fixed_outside_trt)
                    for b_i, bsp in enumerate(blk_specs_p):
                        pool_b = bsp["pool_idxs"]
                        for k_sel in scfg[b_i]:
                            picked_s.append(pool_b[k_sel])
                    perm_trt_index_tuples.append(tuple(sorted(picked_s)))

                eval_allocs = len(perm_trt_index_tuples) + 1
                permutation_design_summary = {
                    "mode": perm_mode_str,
                    "designIdentifiability": design_identifiability,
                    "estimableTreatmentContrast": estimable_treatment_contrast,
                    "residualDegreesOfFreedom": design_residual_df,
                    "independentUnitsSummary": independent_units_summary,
                    "sharedBlockCount": len(blk_specs_p),
                    "sharedBlocks": [str(bsp["block"]) for bsp in blk_specs_p],
                    "blockWeights": {str(bsp["block"]): round(float(bsp["wb"]), 6) for bsp in blk_specs_p},
                    "biologicalUnitSummary": biological_unit_summary,
                    "permutationSeed": perm_seed_int,
                    "requestedPermutations": effective_req_perms,
                    "totalDistinctExchangeableAllocations": total_distinct,
                    "distinctAllocationsEvaluated": eval_allocs,
                    "nonIdentityPermutationsEvaluated": len(perm_trt_index_tuples),
                    "minAchievablePermutationP": round(1.0 / float(eval_allocs), 6),
                    "fdrResolutionSufficient": False,
                }
        else:
            u_c = int(equivariant_rep_design["u_c"])
            u_t = int(equivariant_rep_design["u_t"])
            shared_blks_u = list(equivariant_rep_design["shared_passage_blocks"])
            total_distinct = math.comb(u_c + u_t, u_t) if (u_c >= 1 and u_t >= 1) else 1
            if total_distinct >= 2:
                obs_trt_tuple = tuple(range(u_c, u_c + u_t))
                if (total_distinct - 1) <= max_non_id:
                    for comb in itertools.combinations(range(u_c + u_t), u_t):
                        if comb != obs_trt_tuple:
                            perm_trt_index_tuples.append(comb)
                    perm_mode_str = "exact_unit_combination_enumeration"
                else:
                    seen_combs: set[tuple[int, ...]] = {obs_trt_tuple}
                    all_u_idxs = list(range(u_c + u_t))
                    attempts = 0
                    while len(perm_trt_index_tuples) < max_non_id and attempts < max_non_id * 16:
                        attempts += 1
                        cand_c = tuple(sorted(rng_perm.sample(all_u_idxs, u_t)))
                        if cand_c not in seen_combs:
                            seen_combs.add(cand_c)
                            perm_trt_index_tuples.append(cand_c)
                    perm_mode_str = "unique_unit_combination_monte_carlo"

                eval_allocs = len(perm_trt_index_tuples) + 1
                is_rep_passages = bool(
                    biological_unit_summary is not None
                    and biological_unit_summary["nestedWithinTreatment"]
                    and biological_unit_summary.get("repeatedMeasuresDetected")
                )
                permutation_design_summary = {
                    "mode": perm_mode_str,
                    "designIdentifiability": design_identifiability,
                    "estimableTreatmentContrast": estimable_treatment_contrast,
                    "residualDegreesOfFreedom": design_residual_df,
                    "independentUnitsSummary": independent_units_summary,
                    "independentControlUnits": u_c,
                    "independentTreatmentUnits": u_t,
                    "biologicalUnitSummary": biological_unit_summary,
                    "permutationSeed": perm_seed_int,
                    "repeatedPassageBlocks": shared_blks_u if is_rep_passages else [],
                    "passageSignFlipAllocationsIfIndependent": (
                        (1 << len(shared_blks_u)) if (is_rep_passages and len(shared_blks_u) >= 2) else None
                    ),
                    "passageBlocksExchangeableForGenotype": False if is_rep_passages else None,
                    "requestedPermutations": effective_req_perms,
                    "totalDistinctExchangeableAllocations": total_distinct,
                    "distinctAllocationsEvaluated": eval_allocs,
                    "nonIdentityPermutationsEvaluated": len(perm_trt_index_tuples),
                    "minAchievablePermutationP": round(1.0 / float(eval_allocs), 6),
                    "fdrResolutionSufficient": False,
                }

    # Precompute label-invariant pooled log2 expression covariate (`AveExpr`) for multi-replicate designs
    pooled_ave_log2_by_gene: dict[str, float] | None = None
    if equivariant_rep_design is not None:
        eff_p_all: list[dict[str, float]] = equivariant_rep_design["eff_profiles"]
        n_eff_all = max(1, len(eff_p_all))
        pooled_ave_log2_by_gene = {
            g: math.fsum(p_cell[g] for p_cell in eff_p_all) / n_eff_all
            for g in common_genes
        }

    def _evaluate_scope(
        iso_ratios_for_scope: dict[str, float] | None,
        utr_profiles_for_scope: dict[str, list[dict[str, Any]]] | None,
        site_ratios_for_scope: dict[str, dict[str, float]] | None,
    ) -> dict[str, Any]:
        family_targets: dict[str, list[tuple[str, float, int]]] = {}
        gene_total_affinity: dict[str, float] = {g: 0.0 for g in common_genes}
        silenced_by_fam: Counter[str] = Counter()
        for prow in filtered_pred_rows:
            fam_key = str(prow["targetscan_family"])
            gene = str(prow["gene_symbol"])
            raw_fam_recs = by_fam_gene_sites.get((fam_key, gene)) if by_fam_gene_sites else None
            dom_g_scope = fam_dominant_guide.get(fam_key)
            if site_bundle["has_sites"]:
                if dom_g_scope:
                    s_recs_res, _ = _ec._resolve_canonical_guide_gene_db_site_records(
                        site_bundle, dom_g_scope, (fam_key,), gene
                    )
                elif raw_fam_recs:
                    s_recs_res = [
                        r_f for r_f in raw_fam_recs if not _ec._is_guide_specific_3prime_compensatory_site(r_f[4])
                    ]
                else:
                    s_recs_res = []
                if raw_fam_recs and not s_recs_res:
                    # Target row arose solely from a paralog-specific 3'-compensatory site not owned by this family/guide
                    continue
                cf_extra = rev_custom_fasta_recs_by_fam_gene.get((fam_key, gene))
                if s_recs_res and cf_extra:
                    # P2-02: Union DB sites with de novo custom FASTA sites (deduplicating overlapping coordinates on same transcript base)
                    merged_sr: list[tuple[Any, ...]] = list(s_recs_res)
                    seen_sr_coords = {
                        (str(r_s[1] or "").split(".", 1)[0], int(r_s[2]), int(r_s[3]))
                        for r_s in s_recs_res
                    }
                    for r_cf in cf_extra:
                        ck_cf = (str(r_cf[1] or "").split(".", 1)[0], int(r_cf[2]), int(r_cf[3]))
                        if ck_cf not in seen_sr_coords:
                            seen_sr_coords.add(ck_cf)
                            merged_sr.append(r_cf)
                    s_recs = merged_sr
                    # Also ensure custom FASTA de novo sites are appended onto `verifiedPhysicalDbSitesByOwner` when sequence profiles are active
                    if utr_profiles_for_scope and gene in utr_profiles_for_scope:
                        for e_up in utr_profiles_for_scope[gene]:
                            v_map = e_up.get("verifiedPhysicalDbSitesByOwner")
                            if isinstance(v_map, dict):
                                tx_e_b = str(e_up.get("transcriptId") or "").split(".", 1)[0]
                                fam_ok_k = f"fam:{fam_key}"
                                cur_v_list = list(v_map.get(fam_ok_k) or [])
                                cur_v_coords = {(int(vx["utrStart"]), int(vx["utrEnd"])) for vx in cur_v_list}
                                added_v = False
                                for r_cf in cf_extra:
                                    tx_cf_b = str(r_cf[1] or "").split(".", 1)[0]
                                    if (not tx_e_b or not tx_cf_b or tx_e_b == tx_cf_b) and (int(r_cf[2]), int(r_cf[3])) not in cur_v_coords:
                                        cur_v_coords.add((int(r_cf[2]), int(r_cf[3])))
                                        cur_v_list.append(
                                            {
                                                "utrStart": int(r_cf[2]),
                                                "utrEnd": int(r_cf[3]),
                                                "siteType": str(r_cf[4]),
                                                "adoptedContextScore": float(r_cf[5]),
                                                "adoptedDefaultAir": float(r_cf[7]),
                                                "adoptedKaRel": float(r_cf[8]),
                                                "adoptedLnKd": float(r_cf[9]) if r_cf[9] is not None else None,
                                            }
                                        )
                                        added_v = True
                                if added_v:
                                    v_map[fam_ok_k] = cur_v_list
                else:
                    s_recs = s_recs_res if s_recs_res else cf_extra
            else:
                s_recs = rev_custom_fasta_recs_by_fam_gene.get((fam_key, gene))
            rev_guide_auth = bool(
                s_recs
                and (
                    (
                        dom_g_scope
                        and site_bundle.get("has_guide_sites")
                        and (dom_g_scope, gene) in (site_bundle.get("by_guide_gene") or {})
                    )
                    or ((fam_key, gene) in rev_custom_fasta_recs_by_fam_gene)
                )
            )
            rev_guides_scope = (dom_g_scope,) if dom_g_scope else tuple(family_to_members.get(fam_key) or ())
            # S-03 (3B): Include `guide:<mirna>` prefixes so guide-scoped `siteAffinityOverrides` & `siteIsoformRatios` match!
            rev_owner_keys = tuple(
                dict.fromkeys(
                    [
                        *(f"guide:{g_rv}" for g_rv in (rev_guides_scope or ())),
                        *(rev_guides_scope or ()),
                        f"fam:{fam_key}",
                    ]
                )
            )
            rev_canon_name = dom_g_scope or (rev_guides_scope[0] if rev_guides_scope else None)
            _, _ref_w, ref_aff, _ref_air, _, _, _, _, _ = _ec.evaluate_family_gene_with_site_usage(
                prow,
                s_recs,
                has_prov=has_prov,
                site_owner_keys=rev_owner_keys,
                site_records_authoritative=rev_guide_auth,
                canonical_name=rev_canon_name,
                masked_site_keys=rev_masked_sites_opt,
                physical_site_affinity_overrides=rev_aff_overrides,
            )
            (
                _,
                _eff_w,
                eff_aff,
                _eff_air,
                eff_sites,
                _eff_types,
                _eff_span,
                ratio_applied,
                _umode,
            ) = _ec.evaluate_family_gene_with_site_usage(
                prow,
                s_recs,
                has_prov=has_prov,
                gene_isoform_ratios=iso_ratios_for_scope,
                utr_isoform_profiles=utr_profiles_for_scope,
                site_isoform_ratios=site_ratios_for_scope,
                site_owner_keys=rev_owner_keys,
                site_records_authoritative=rev_guide_auth,
                canonical_name=rev_canon_name,
                masked_site_keys=rev_masked_sites_opt,
                physical_site_affinity_overrides=rev_aff_overrides,
            )
            if eff_aff <= 0.01 or eff_sites <= 0:
                if ratio_applied and ref_aff > 0.01:
                    silenced_by_fam[fam_key] += 1
                continue
            if s_recs:
                bio_kd_sum = 0.0
                for _g, _tx, us, ue, _st, _ucs, _wcs, def_air, ka_rel, _ln_kd in s_recs:
                    tx_f_r = str(_tx or "").strip()
                    tx_b_r = tx_f_r.split(".", 1)[0] if tx_f_r else ""
                    prof_al_r: list[str] = []
                    if utr_profiles_for_scope and gene in utr_profiles_for_scope:
                        for e_pr in utr_profiles_for_scope[gene]:
                            if str(e_pr.get("transcriptId") or "") == tx_f_r or str(e_pr.get("sequenceClassId") or "") == tx_f_r:
                                for al_x in (e_pr.get("transcriptAliases") or ()):
                                    s_al = str(al_x).strip()
                                    if s_al:
                                        prof_al_r.append(s_al)
                                        if "." in s_al:
                                            prof_al_r.append(s_al.split(".", 1)[0])
                    tx_al_rev = list(dict.fromkeys(([tx_b_r] if tx_b_r and tx_b_r != tx_f_r else []) + prof_al_r)) or None
                    if rev_masked_sites_opt and any(
                        _ec._is_site_masked(
                            rev_masked_sites_opt,
                            g_rv,
                            gene,
                            int(us),
                            int(ue),
                            tx_cls=tx_f_r or tx_b_r,
                            tx_aliases=tx_al_rev,
                        )
                        for g_rv in (rev_guides_scope or (fam_key,))
                    ):
                        continue
                    ov_rec_r = None
                    if rev_aff_overrides:
                        for g_rv in (rev_guides_scope or (fam_key,)):
                            ov_rec_r = _ec._lookup_site_affinity_override(
                                rev_aff_overrides,
                                gene,
                                tx_f_r or tx_b_r,
                                f"guide:{g_rv}",
                                g_rv,
                                int(us),
                                int(ue),
                                tx_aliases=tx_al_rev,
                            )
                            if ov_rec_r is not None:
                                break
                    # S-03 (3B): `ov_rec_r[0]` IS ALREADY `ka_rel = exp(-ln_kd)` (never apply `exp(-ka_rel)`!).
                    ka_eff_r = (
                        max(0.0, float(ov_rec_r[0]))
                        if isinstance(ov_rec_r, tuple)
                        else (
                            float(ov_rec_r["kaRel"])
                            if (isinstance(ov_rec_r, dict) and ov_rec_r.get("kaRel") is not None)
                            else float(ka_rel)
                        )
                    )
                    u_gs, _ = _ec.resolve_site_availability_for_gene(
                        gene,
                        us,
                        ue,
                        def_air,
                        site_transcript_id=_tx,
                        gene_isoform_ratios=iso_ratios_for_scope,
                        utr_isoform_profiles=utr_profiles_for_scope,
                        site_isoform_ratios=site_ratios_for_scope,
                        site_owner_keys=rev_owner_keys,
                    )
                    if u_gs > _ec.ACTIVE_SITE_AVAILABILITY_MIN:
                        bio_kd_sum += u_gs * min(1.2, math.log1p(ka_eff_r) / 5.0) * 0.35
                comb_aff = 0.65 * eff_aff + 0.35 * bio_kd_sum
            else:
                comb_aff = eff_aff
            sites = max(1, eff_sites)
            family_targets.setdefault(fam_key, []).append((gene, comb_aff, sites))
            gene_total_affinity[gene] = gene_total_affinity.get(gene, 0.0) + comb_aff

        min_target_threshold = 3
        evaluable_fams = [
            fam
            for fam, tlist in sorted(family_targets.items())
            if len(tlist) >= min_target_threshold and bool(family_to_members.get(fam))
        ]
        excluded_below_threshold_fams = sorted(
            fam
            for fam, tlist in family_targets.items()
            if 0 < len(tlist) < min_target_threshold and bool(family_to_members.get(fam))
        )
        cov_adj = len(common_genes) >= 100 and len(evaluable_fams) >= 15
        n_g = len(common_genes)
        g_to_idx = {g: i_g for i_g, g in enumerate(common_genes)}
        if cov_adj:
            cov_d = {g: math.log1p(gene_total_affinity.get(g, 0.0)) for g in common_genes}
            cov_e = (
                dict(pooled_ave_log2_by_gene)
                if pooled_ave_log2_by_gene is not None
                else {g: math.log2(control_measured_tpm[g] + 1.0) for g in common_genes}
            )
            mean_d = sum(cov_d.values()) / n_g
            mean_e = sum(cov_e.values()) / n_g
            s11 = sum((cov_d[g] - mean_d) ** 2 for g in common_genes) + 1e-6
            s22 = sum((cov_e[g] - mean_e) ** 2 for g in common_genes) + 1e-6
            s12 = sum((cov_d[g] - mean_d) * (cov_e[g] - mean_e) for g in common_genes)
            det = s11 * s22 - s12 * s12
        else:
            cov_d = {}
            cov_e = {}
            mean_d = 0.0
            mean_e = 0.0
            s11 = 1.0
            s22 = 1.0
            s12 = 0.0
            det = 0.0

        cov_d_centered = [cov_d[g] - mean_d for g in common_genes] if cov_adj else []
        cov_e_centered = [cov_e[g] - mean_e for g in common_genes] if cov_adj else []

        def _deconfound_unclipped_lfc(raw_y_list: list[float]) -> tuple[list[float], float]:
            """Apply linear centering + covariate regression WITHOUT Huber clipping (preserves exact physical log2FC & donor linearity)."""
            my = math.fsum(raw_y_list) / n_g
            if cov_adj and det > 1e-9:
                s1y = math.fsum(cov_d_centered[i] * (raw_y_list[i] - my) for i in range(n_g))
                s2y = math.fsum(cov_e_centered[i] * (raw_y_list[i] - my) for i in range(n_g))
                b1 = (s22 * s1y - s12 * s2y) / det
                b2 = (s11 * s2y - s12 * s1y) / det
                u_list = [
                    (raw_y_list[i] - my) - b1 * cov_d_centered[i] - b2 * cov_e_centered[i]
                    for i in range(n_g)
                ]
            else:
                u_list = [raw_y_list[i] - my for i in range(n_g)]
            return u_list, math.fsum(u_list)

        def _preprocess_lfc_list(raw_y_list: list[float]) -> tuple[list[float], float, float, float]:
            """Apply identical label-invariant covariate regression + Huber MAD winsorization to any LFC vector."""
            r_list, _u_sum = _deconfound_unclipped_lfc(raw_y_list)
            if n_g >= 100:
                r_med = _ec._median_float(r_list)
                r_mad = max(1.4826 * _ec._median_float([abs(v - r_med) for v in r_list]), 0.12)
                hb = 3.2 * r_mad
                r_list = [max(-hb, min(hb, v - r_med)) for v in r_list]
            r_sum = math.fsum(r_list)
            raw_r_var = math.fsum(v * v for v in r_list) / max(1, n_g - 1)
            r_std_enrich = max(math.sqrt(raw_r_var), 0.12)
            return r_list, r_sum, r_std_enrich, raw_r_var

        # Prebuild family target index structures once for exact symmetry between observed and permuted allocations
        fam_specs_idx: list[tuple[list[int], list[float], list[float], int, bool]] = []
        for fam in evaluable_fams:
            tlist_f = family_targets[fam]
            f_gidxs: list[int] = []
            f_ak: list[float] = []
            f_sr: list[float] = []
            for gene, aff, sites in tlist_f:
                f_gidxs.append(g_to_idx[gene])
                f_ak.append(aff * (1.0 + 0.15 * min(3, sites - 1)))
                f_sr.append(math.sqrt(max(1.0, float(correction_r.get(gene, 1.0)))))
            n_bg_f = max(1, n_g - len(tlist_f))
            use_bg_f = n_g > len(tlist_f) + 2
            fam_specs_idx.append((f_gidxs, f_ak, f_sr, n_bg_f, use_bg_f))

        # Equivariant full-pipeline permutation evaluation (re-estimating OLS contrast, s_g^2, EB SE, precision_tau,
        # covariate/Huber residuals, orthonormal residual CAMERA VIF, and scale-aware Var_pop identically on every allocation!)
        perm_z_gain_by_fam: list[list[float]] = [[] for _ in evaluable_fams]
        perm_z_loss_by_fam: list[list[float]] = [[] for _ in evaluable_fams]
        perm_r_vecs: list[tuple[Any, float]] = []
        perm_neg_y_vecs: list[tuple[Any, float]] = []

        if exchangeable_allocations_allowed and perm_trt_index_tuples and equivariant_rep_design is not None:
            eff_p_mat_src: list[dict[str, float]] = equivariant_rep_design["eff_profiles"]
            q0_rep: list[list[float]] = equivariant_rep_design["q0_cols"]
            df_rep = int(equivariant_rep_design["df_res"])
            _chi2_med_factors_p = {1: 0.45493642, 2: 0.69314718, 3: 0.78868826, 4: 0.83917349, 5: 0.86985312}
            chi2_med_div_rep = _chi2_med_factors_p.get(int(df_rep), (1.0 - 2.0 / (9.0 * max(1.0, float(df_rep)))) ** 3)
            n_eff_r = len(eff_p_mat_src)
            perm_is_dl = (
                str(equivariant_rep_design.get("donor_aggregation") or "") == "random_effects_dl"
                and int(equivariant_rep_design.get("n_eff_c") or 0) >= 4
                and bool(equivariant_rep_design.get("within_donor_var_by_gene"))
            )
            dl_donor_order: list[str] = list(equivariant_rep_design.get("paired_donor_order") or [])
            dl_raw_by_donor: dict[str, dict[str, float]] = equivariant_rep_design.get("per_donor_raw_lfc_by_donor") or {}
            dl_vw_by_gene: dict[str, list[float]] = equivariant_rep_design.get("within_donor_var_by_gene") or {}
            n_pd_dl = len(dl_donor_order)

            if _ec.HAS_NUMPY and getattr(_ec.np, "asarray", None) is not None:
                y_mat_np = _ec.np.asarray(
                    [[eff_p_mat_src[j][g] for j in range(n_eff_r)] for g in common_genes],
                    dtype=_ec.np.float64,
                )
                if q0_rep:
                    q0_np = _ec.np.asarray(q0_rep, dtype=_ec.np.float64).T  # shape: (n_eff_r, r0)
                    y_perp_np = y_mat_np - (y_mat_np @ q0_np) @ q0_np.T
                else:
                    q0_np = _ec.np.zeros((n_eff_r, 0), dtype=_ec.np.float64)
                    y_perp_np = y_mat_np.copy()
                tss_np = _ec.np.sum(y_perp_np * y_perp_np, axis=1)
                cov_d_np = _ec.np.asarray(cov_d_centered, dtype=_ec.np.float64) if cov_adj else None
                cov_e_np = _ec.np.asarray(cov_e_centered, dtype=_ec.np.float64) if cov_adj else None
                if perm_is_dl and n_pd_dl >= 4:
                    dl_d_raw_np = _ec.np.asarray(
                        [[dl_raw_by_donor[uk][g] for uk in dl_donor_order] for g in common_genes],
                        dtype=_ec.np.float64,
                    )
                    dl_v_ws_np = _ec.np.asarray([dl_vw_by_gene[g] for g in common_genes], dtype=_ec.np.float64)
                    dl_w_fe_np = 1.0 / _ec.np.maximum(1e-6, dl_v_ws_np)
                    dl_sum_w_fe_np = _ec.np.maximum(1e-12, _ec.np.sum(dl_w_fe_np, axis=1))
                    dl_c_np = _ec.np.maximum(1e-9, dl_sum_w_fe_np - _ec.np.sum(dl_w_fe_np * dl_w_fe_np, axis=1) / dl_sum_w_fe_np)
                else:
                    dl_d_raw_np = None
                    dl_v_ws_np = None
                    dl_w_fe_np = None
                    dl_sum_w_fe_np = None
                    dl_c_np = None
                fam_np_specs = [
                    (
                        _ec.np.asarray(fg_i, dtype=_ec.np.int64),
                        _ec.np.asarray(fak_i, dtype=_ec.np.float64),
                        _ec.np.asarray(fsr_i, dtype=_ec.np.float64),
                        nbg_i,
                        ubg_i,
                    )
                    for fg_i, fak_i, fsr_i, nbg_i, ubg_i in fam_specs_idx
                ]

                for trt_tup in perm_trt_index_tuples:
                    t_np = _ec.np.zeros(n_eff_r, dtype=_ec.np.float64)
                    t_np[list(trt_tup)] = 1.0
                    t_tilde_np = t_np - q0_np @ (q0_np.T @ t_np) if q0_np.shape[1] > 0 else t_np
                    w_tot_a = float(_ec.np.sum(t_tilde_np * t_tilde_np))
                    if w_tot_a <= 1e-9:
                        continue
                    sqrt_w_a = math.sqrt(w_tot_a)
                    ut_np = t_tilde_np / sqrt_w_a
                    pg_np = y_perp_np @ ut_np
                    lfc_np = pg_np / sqrt_w_a

                    if df_rep >= 1:
                        rss_np = _ec.np.maximum(0.0, tss_np - pg_np * pg_np)
                        s2_np = rss_np / float(df_rep)
                        if perm_is_dl and dl_d_raw_np is not None and dl_v_ws_np is not None and dl_w_fe_np is not None and dl_sum_w_fe_np is not None and dl_c_np is not None:
                            t_set_dl = set(trt_tup)
                            signs_dl = _ec.np.asarray(
                                [1.0 if (n_pd_dl + d_i) in t_set_dl else -1.0 for d_i in range(n_pd_dl)],
                                dtype=_ec.np.float64,
                            )
                            d_perm_np = dl_d_raw_np * signs_dl[None, :]
                            mu_fe_np = _ec.np.sum(dl_w_fe_np * d_perm_np, axis=1) / dl_sum_w_fe_np
                            q_het_np = _ec.np.sum(dl_w_fe_np * ((d_perm_np - mu_fe_np[:, None]) ** 2), axis=1)
                            tau_sq_dl_np = _ec.np.maximum(0.0, (q_het_np - float(n_pd_dl - 1)) / dl_c_np)
                            w_re_np = 1.0 / _ec.np.maximum(1e-6, dl_v_ws_np + tau_sq_dl_np[:, None])
                            sum_w_re_np = _ec.np.maximum(1e-12, _ec.np.sum(w_re_np, axis=1))
                            lfc_np = _ec.np.sum(w_re_np * d_perm_np, axis=1) / sum_w_re_np
                            se_sq_np = _ec.np.maximum(1e-6, 1.0 / sum_w_re_np)
                        else:
                            s0_sq_a = max(1e-4, float(_ec.np.median(s2_np)) / max(0.25, chi2_med_div_rep))
                            mod_s2_np = (4.0 * s0_sq_a + float(df_rep) * s2_np) / (4.0 + float(df_rep))
                            se_sq_np = _ec.np.maximum(1e-6, mod_s2_np / w_tot_a)
                        my_a = float(_ec.np.mean(lfc_np))
                        yc_np = lfc_np - my_a
                        se_np = _ec.np.sqrt(se_sq_np)
                        med_se_a = max(1e-6, float(_ec.np.median(se_np)))
                        emp_var_a = float(_ec.np.sum(yc_np * yc_np)) / max(1, n_g - 1)
                        prior_bio_a = max(0.04, emp_var_a - med_se_a * med_se_a)
                        ref_sc_a = math.sqrt(prior_bio_a + med_se_a * med_se_a)
                        tau_np = _ec.np.clip(ref_sc_a / _ec.np.sqrt(prior_bio_a + se_sq_np), 0.25, 2.5)
                        tot_se_sq_a = float(_ec.np.sum(se_sq_np))
                        med_se_sq_a = med_se_a * med_se_a
                        res_mat_np = (y_perp_np - _ec.np.outer(pg_np, ut_np)) / _ec.np.sqrt(_ec.np.maximum(1e-12, s2_np))[:, None]
                    else:
                        my_a = float(_ec.np.mean(lfc_np))
                        yc_np = lfc_np - my_a
                        se_sq_np = _ec.np.zeros(n_g, dtype=_ec.np.float64)
                        se_np = _ec.np.zeros(n_g, dtype=_ec.np.float64)
                        tau_np = _ec.np.ones(n_g, dtype=_ec.np.float64)
                        tot_se_sq_a = 0.0
                        med_se_sq_a = 0.0
                        res_mat_np = None

                    if cov_adj and det > 1e-9 and cov_d_np is not None and cov_e_np is not None:
                        s1y_a = float(_ec.np.dot(cov_d_np, yc_np))
                        s2y_a = float(_ec.np.dot(cov_e_np, yc_np))
                        b1_a = (s22 * s1y_a - s12 * s2y_a) / det
                        b2_a = (s11 * s2y_a - s12 * s1y_a) / det
                        r_np = yc_np - b1_a * cov_d_np - b2_a * cov_e_np
                    else:
                        r_np = yc_np
                    if n_g >= 100:
                        rmed_a = float(_ec.np.median(r_np))
                        rmad_a = max(1.4826 * float(_ec.np.median(_ec.np.abs(r_np - rmed_a))), 0.12)
                        hb_a = 3.2 * rmad_a
                        r_np = _ec.np.clip(r_np - rmed_a, -hb_a, hb_a)
                    r_sum_a = float(_ec.np.sum(r_np))
                    raw_r_var_a = float(_ec.np.sum(r_np * r_np)) / max(1, n_g - 1)
                    sigma_bio_sq_a = max(0.0, raw_r_var_a - med_se_sq_a) if df_rep >= 1 else max(0.0144, raw_r_var_a)
                    sig_tot_perm_a = math.sqrt(max(1e-6, sigma_bio_sq_a + med_se_sq_a))
                    perm_r_vecs.append((r_np, sig_tot_perm_a))
                    perm_neg_y_vecs.append((-lfc_np, sig_tot_perm_a))

                    for f_i, (fg_np, fak_np, fsr_np, nbg_i, ubg_i) in enumerate(fam_np_specs):
                        rf_np = r_np[fg_np]
                        tsum_a = float(_ec.np.sum(rf_np))
                        bg_a = (r_sum_a - tsum_a) / float(nbg_i) if ubg_i else 0.0
                        yf_np = rf_np - bg_a
                        tau_f = tau_np[fg_np]
                        wg_np = (fak_np * tau_f) / fsr_np
                        wl_np = (fak_np * tau_f) * fsr_np
                        w_up_l1_a = float(_ec.np.sum(wg_np))
                        w_up_l2_a = float(_ec.np.sum(wg_np * wg_np))
                        w_dn_l1_a = float(_ec.np.sum(wl_np))
                        w_dn_l2_a = float(_ec.np.sum(wl_np * wl_np))
                        dot_up_a = float(_ec.np.dot(wg_np, -yf_np))
                        dot_dn_a = float(_ec.np.dot(wl_np, yf_np))

                        gw_u = (w_up_l2_a / (w_up_l1_a * w_up_l1_a)) if w_up_l1_a > 1e-12 else 1.0
                        gw_d = (w_dn_l2_a / (w_dn_l1_a * w_dn_l1_a)) if w_dn_l1_a > 1e-12 else 1.0
                        vif_up_a = 1.0
                        vif_dn_a = 1.0
                        rho_u = 0.0
                        rho_d = 0.0
                        if res_mat_np is not None and len(fg_np) >= 3:
                            rmat_f = res_mat_np[fg_np]
                            if w_up_l1_a > 1e-12 and gw_u < 0.999:
                                uvec_u = (wg_np / w_up_l1_a) @ rmat_f
                                var_u_a = float(_ec.np.sum(uvec_u * uvec_u)) / float(df_rep)
                                rho_u = max(0.0, min(0.99, (var_u_a - gw_u) / max(1e-6, 1.0 - gw_u)))
                                vif_up_a = max(1.0, 1.0 + ((1.0 / max(1e-6, gw_u)) - 1.0) * rho_u)
                            if w_dn_l1_a > 1e-12 and gw_d < 0.999:
                                uvec_d = (wl_np / w_dn_l1_a) @ rmat_f
                                var_d_a = float(_ec.np.sum(uvec_d * uvec_d)) / float(df_rep)
                                rho_d = max(0.0, min(0.99, (var_d_a - gw_d) / max(1e-6, 1.0 - gw_d)))
                                vif_dn_a = max(1.0, 1.0 + ((1.0 / max(1e-6, gw_d)) - 1.0) * rho_d)

                        bg_inv = (1.0 / float(nbg_i)) if ubg_i else 0.0
                        if df_rep >= 1 and w_up_l1_a > 1e-12 and w_dn_l1_a > 1e-12:
                            se_f = se_np[fg_np]
                            se_sq_f = se_sq_np[fg_np]
                            bg_se_sq = max(0.0, tot_se_sq_a - float(_ec.np.sum(se_sq_f))) / float(nbg_i * nbg_i) if ubg_i else 0.0
                            wn_u = wg_np / w_up_l1_a
                            wn_d = wl_np / w_dn_l1_a
                            mv_u = (1.0 - rho_u) * float(_ec.np.sum(wn_u * wn_u * se_sq_f)) + rho_u * (float(_ec.np.dot(wn_u, se_f)) ** 2) + bg_se_sq
                            mv_d = (1.0 - rho_d) * float(_ec.np.sum(wn_d * wn_d * se_sq_f)) + rho_d * (float(_ec.np.dot(wn_d, se_f)) ** 2) + bg_se_sq
                            sd_u_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_u * vif_up_a + bg_inv) + mv_u))
                            sd_d_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_d * vif_dn_a + bg_inv) + mv_d))
                            perm_z_gain_by_fam[f_i].append((dot_up_a / w_up_l1_a) / sd_u_tot)
                            perm_z_loss_by_fam[f_i].append((dot_dn_a / w_dn_l1_a) / sd_d_tot)
                        else:
                            sd_u_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_u * vif_up_a + bg_inv)))
                            sd_d_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_d * vif_dn_a + bg_inv)))
                            perm_z_gain_by_fam[f_i].append((dot_up_a / max(1e-12, w_up_l1_a)) / sd_u_tot)
                            perm_z_loss_by_fam[f_i].append((dot_dn_a / max(1e-12, w_dn_l1_a)) / sd_d_tot)
            else:
                y_perp_py: list[list[float]] = []
                tss_py: list[float] = []
                for g in common_genes:
                    yv = [eff_p_mat_src[j][g] for j in range(n_eff_r)]
                    yv_p, tss_v = _project_orth_to_q0(yv, q0_rep, n_eff_r)
                    y_perp_py.append(yv_p)
                    tss_py.append(tss_v)

                for trt_tup in perm_trt_index_tuples:
                    t_set_a = set(trt_tup)
                    t_py = [1.0 if j in t_set_a else 0.0 for j in range(n_eff_r)]
                    t_tilde_py, w_tot_a = _project_orth_to_q0(t_py, q0_rep, n_eff_r)
                    if w_tot_a <= 1e-9:
                        continue
                    sqrt_w_a = math.sqrt(w_tot_a)
                    ut_py = [v / sqrt_w_a for v in t_tilde_py]
                    pg_py = [math.fsum(y_perp_py[i_g][j] * ut_py[j] for j in range(n_eff_r)) for i_g in range(n_g)]
                    lfc_py = [pg_py[i_g] / sqrt_w_a for i_g in range(n_g)]

                    if df_rep >= 1:
                        s2_py = [max(0.0, tss_py[i_g] - pg_py[i_g] * pg_py[i_g]) / float(df_rep) for i_g in range(n_g)]
                        if perm_is_dl and n_pd_dl >= 4:
                            signs_dl_py = [1.0 if (n_pd_dl + d_i) in t_set_a else -1.0 for d_i in range(n_pd_dl)]
                            se_sq_py = []
                            for i_g, g_dl in enumerate(common_genes):
                                v_ws_g = dl_vw_by_gene[g_dl]
                                d_vals_p = [signs_dl_py[d_i] * dl_raw_by_donor[dl_donor_order[d_i]][g_dl] for d_i in range(n_pd_dl)]
                                w_fe_g = [1.0 / max(1e-6, vw) for vw in v_ws_g]
                                sw_fe_g = max(1e-12, math.fsum(w_fe_g))
                                mu_fe_g = math.fsum(w_fe_g[d_i] * d_vals_p[d_i] for d_i in range(n_pd_dl)) / sw_fe_g
                                q_het_g = math.fsum(w_fe_g[d_i] * ((d_vals_p[d_i] - mu_fe_g) ** 2) for d_i in range(n_pd_dl))
                                c_dl_g = max(1e-9, sw_fe_g - (math.fsum(w * w for w in w_fe_g) / sw_fe_g))
                                tau_sq_g = max(0.0, (q_het_g - float(n_pd_dl - 1)) / c_dl_g)
                                w_re_g = [1.0 / max(1e-6, v_ws_g[d_i] + tau_sq_g) for d_i in range(n_pd_dl)]
                                sw_re_g = max(1e-12, math.fsum(w_re_g))
                                lfc_py[i_g] = math.fsum(w_re_g[d_i] * d_vals_p[d_i] for d_i in range(n_pd_dl)) / sw_re_g
                                se_sq_py.append(max(1e-6, 1.0 / sw_re_g))
                        else:
                            s0_sq_a = max(1e-4, _ec._median_float(s2_py) / max(0.25, chi2_med_div_rep))
                            se_sq_py = [
                                max(1e-6, ((4.0 * s0_sq_a + float(df_rep) * s2_py[i_g]) / (4.0 + float(df_rep))) / w_tot_a)
                                for i_g in range(n_g)
                            ]
                        my_py = math.fsum(lfc_py) / n_g
                        se_py = [math.sqrt(v) for v in se_sq_py]
                        med_se_a = max(1e-6, _ec._median_float(se_py))
                        emp_var_a = math.fsum((v - my_py) ** 2 for v in lfc_py) / max(1, n_g - 1)
                        prior_bio_a = max(0.04, emp_var_a - med_se_a * med_se_a)
                        ref_sc_a = math.sqrt(prior_bio_a + med_se_a * med_se_a)
                        tau_py = [
                            max(0.25, min(2.5, ref_sc_a / math.sqrt(prior_bio_a + se_sq_py[i_g])))
                            for i_g in range(n_g)
                        ]
                        tot_se_sq_a = math.fsum(se_sq_py)
                        med_se_sq_a = med_se_a * med_se_a
                        res_mat_py: list[list[float]] | None = []
                        for i_g in range(n_g):
                            inv_sd = 1.0 / math.sqrt(max(1e-12, s2_py[i_g]))
                            yp_row = y_perp_py[i_g]
                            pg_v = pg_py[i_g]
                            res_mat_py.append([(yp_row[j] - pg_v * ut_py[j]) * inv_sd for j in range(n_eff_r)])
                    else:
                        se_sq_py = [0.0] * n_g
                        se_py = [0.0] * n_g
                        tau_py = [1.0] * n_g
                        tot_se_sq_a = 0.0
                        med_se_sq_a = 0.0
                        res_mat_py = None

                    r_py, r_sum_a, _r_std_a, raw_r_var_a = _preprocess_lfc_list(lfc_py)
                    sigma_bio_sq_a = max(0.0, raw_r_var_a - med_se_sq_a) if df_rep >= 1 else max(0.0144, raw_r_var_a)
                    sig_tot_py_a = math.sqrt(max(1e-6, sigma_bio_sq_a + med_se_sq_a))
                    perm_r_vecs.append((r_py, sig_tot_py_a))
                    perm_neg_y_vecs.append(([-float(v_l) for v_l in lfc_py], sig_tot_py_a))
                    for f_i, (fg_i, fak_i, fsr_i, nbg_i, ubg_i) in enumerate(fam_specs_idx):
                        tsum_a = math.fsum(r_py[ig] for ig in fg_i)
                        bg_a = (r_sum_a - tsum_a) / float(nbg_i) if ubg_i else 0.0
                        w_up_l1_a = 0.0
                        w_up_l2_a = 0.0
                        w_dn_l1_a = 0.0
                        w_dn_l2_a = 0.0
                        dot_up_a = 0.0
                        dot_dn_a = 0.0
                        wg_list_a: list[tuple[int, float]] = []
                        wl_list_a: list[tuple[int, float]] = []
                        for k_t, ig in enumerate(fg_i):
                            yv_t = r_py[ig] - bg_a
                            base_wt = fak_i[k_t] * tau_py[ig]
                            wg_v = base_wt / fsr_i[k_t]
                            wl_v = base_wt * fsr_i[k_t]
                            w_up_l1_a += wg_v
                            w_up_l2_a += wg_v * wg_v
                            dot_up_a += wg_v * (-yv_t)
                            wg_list_a.append((ig, wg_v))
                            w_dn_l1_a += wl_v
                            w_dn_l2_a += wl_v * wl_v
                            dot_dn_a += wl_v * yv_t
                            wl_list_a.append((ig, wl_v))

                        def _vif_rho_py(wp_l: list[tuple[int, float]], wl1_v: float, wl2_v: float) -> tuple[float, float]:
                            if res_mat_py is None or wl1_v <= 1e-12 or len(wp_l) < 3:
                                return 1.0, 0.0
                            gw_v = wl2_v / (wl1_v * wl1_v)
                            if gw_v >= 0.999:
                                return 1.0, 0.0
                            u_c_v = [0.0] * n_eff_r
                            for ig_k, w_v in wp_l:
                                wn_v = w_v / wl1_v
                                r_r = res_mat_py[ig_k]
                                for c_j in range(n_eff_r):
                                    u_c_v[c_j] += wn_v * r_r[c_j]
                            var_u_v = math.fsum(u * u for u in u_c_v) / float(df_rep)
                            rho_v = max(0.0, min(0.99, (var_u_v - gw_v) / max(1e-6, 1.0 - gw_v)))
                            return max(1.0, 1.0 + ((1.0 / max(1e-6, gw_v)) - 1.0) * rho_v), rho_v

                        gw_u = (w_up_l2_a / (w_up_l1_a * w_up_l1_a)) if w_up_l1_a > 1e-12 else 1.0
                        gw_d = (w_dn_l2_a / (w_dn_l1_a * w_dn_l1_a)) if w_dn_l1_a > 1e-12 else 1.0
                        vif_up_a, rho_u = _vif_rho_py(wg_list_a, w_up_l1_a, w_up_l2_a)
                        vif_dn_a, rho_d = _vif_rho_py(wl_list_a, w_dn_l1_a, w_dn_l2_a)
                        bg_inv = (1.0 / float(nbg_i)) if ubg_i else 0.0
                        if df_rep >= 1 and w_up_l1_a > 1e-12 and w_dn_l1_a > 1e-12:
                            sum_se_sq_f = math.fsum(se_sq_py[ig] for ig in fg_i)
                            bg_se_sq = max(0.0, tot_se_sq_a - sum_se_sq_f) / float(nbg_i * nbg_i) if ubg_i else 0.0
                            mv_u = (
                                (1.0 - rho_u) * math.fsum(((w_v / w_up_l1_a) ** 2) * se_sq_py[ig] for ig, w_v in wg_list_a)
                                + rho_u * (math.fsum((w_v / w_up_l1_a) * se_py[ig] for ig, w_v in wg_list_a) ** 2)
                                + bg_se_sq
                            )
                            mv_d = (
                                (1.0 - rho_d) * math.fsum(((w_v / w_dn_l1_a) ** 2) * se_sq_py[ig] for ig, w_v in wl_list_a)
                                + rho_d * (math.fsum((w_v / w_dn_l1_a) * se_py[ig] for ig, w_v in wl_list_a) ** 2)
                                + bg_se_sq
                            )
                            sd_u_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_u * vif_up_a + bg_inv) + mv_u))
                            sd_d_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_d * vif_dn_a + bg_inv) + mv_d))
                            perm_z_gain_by_fam[f_i].append((dot_up_a / w_up_l1_a) / sd_u_tot)
                            perm_z_loss_by_fam[f_i].append((dot_dn_a / w_dn_l1_a) / sd_d_tot)
                        else:
                            sd_u_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_u * vif_up_a + bg_inv)))
                            sd_d_tot = math.sqrt(max(1e-12, sigma_bio_sq_a * (gw_d * vif_dn_a + bg_inv)))
                            perm_z_gain_by_fam[f_i].append((dot_up_a / max(1e-12, w_up_l1_a)) / sd_u_tot)
                            perm_z_loss_by_fam[f_i].append((dot_dn_a / max(1e-12, w_dn_l1_a)) / sd_d_tot)

        obs_r_list, total_res_sum, eff_std_val, obs_raw_r_var = _preprocess_lfc_list([obs_lfc[g] for g in common_genes])
        res_lfc = {common_genes[i_g]: obs_r_list[i_g] for i_g in range(n_g)}
        unclip_obs_list, total_unclip_sum = _deconfound_unclipped_lfc([obs_lfc[g] for g in common_genes])
        unclip_res_lfc = {common_genes[i_g]: unclip_obs_list[i_g] for i_g in range(n_g)}

        # Deconfound per-donor LFC profiles linearly (without clipping) so donor averages equal population average identically
        per_donor_res_by_donor: dict[str, tuple[dict[str, float], float]] = {}
        if paired_donor_order and per_donor_raw_lfc_by_donor:
            for uk in paired_donor_order:
                d_r_list, d_r_sum = _deconfound_unclipped_lfc(
                    [per_donor_raw_lfc_by_donor[uk][g] for g in common_genes]
                )
                per_donor_res_by_donor[uk] = ({common_genes[i_g]: d_r_list[i_g] for i_g in range(n_g)}, d_r_sum)

        re_res_lfc: dict[str, float] | None = None
        re_res_sum = 0.0
        if random_effects_lfc_by_gene is not None:
            re_r_list, re_res_sum = _deconfound_unclipped_lfc(
                [random_effects_lfc_by_gene[g] for g in common_genes]
            )
            re_res_lfc = {common_genes[i_g]: re_r_list[i_g] for i_g in range(n_g)}

        # Deconfound LODO active-estimator LFC profiles linearly so LODO reflects the selected estimator (`equal_donor_mean`, `random_effects_dl`, or `treated_biosample_mean`)
        lodo_res_by_dropped_donor: dict[str, tuple[dict[str, float], float]] = {}
        if lodo_raw_lfc_by_dropped_donor:
            for uk_drop, lodo_raw_map in lodo_raw_lfc_by_dropped_donor.items():
                ld_r_list, ld_r_sum = _deconfound_unclipped_lfc([lodo_raw_map[g] for g in common_genes])
                lodo_res_by_dropped_donor[uk_drop] = ({common_genes[i_g]: ld_r_list[i_g] for i_g in range(n_g)}, ld_r_sum)

        # Precompute measurement SE^2 quantities and isolated SE-observed subspace preprocessing strictly on
        # SE-observed genes (ZERO imputation onto missing-SE genes and ZERO leakage of missing-SE LFCs into
        # covariate residualization, Huber winsorization, background subtraction, or population effect sizes!)
        obs_se_vec: dict[str, float] = dict(valid_obs_se_by_gene)
        se_observed_genes = [g for g in common_genes if g in obs_se_vec]
        se_observed_set = set(se_observed_genes)
        has_obs_se = bool(obs_se_vec)
        n_se_obs = len(se_observed_genes)
        pop_res_lfc: dict[str, float] = res_lfc
        pop_res_sum = total_res_sum
        pop_unclip_res_lfc: dict[str, float] = unclip_res_lfc
        pop_unclip_sum = total_unclip_sum
        pop_per_donor_res_by_donor: dict[str, tuple[dict[str, float], float]] = per_donor_res_by_donor
        pop_re_res_lfc: dict[str, float] | None = re_res_lfc
        pop_re_res_sum = re_res_sum
        pop_lodo_res_by_dropped_donor: dict[str, tuple[dict[str, float], float]] = lodo_res_by_dropped_donor
        if has_obs_se:
            pos_obs_ses = [obs_se_vec[g] for g in se_observed_genes]
            med_obs_se = max(1e-6, _ec._median_float(pos_obs_ses))
            obs_se_sq_vec = {g: obs_se_vec[g] * obs_se_vec[g] for g in se_observed_genes}
            tot_obs_se_sq = math.fsum(obs_se_sq_vec.values())
            med_obs_se_sq = med_obs_se * med_obs_se
            if n_se_obs < n_g:
                evaluable_se_fams_cnt = sum(
                    1
                    for fam_chk in evaluable_fams
                    if sum(1 for g_chk, _, _ in family_targets[fam_chk] if g_chk in se_observed_set) >= min_target_threshold
                )
                cov_adj_se = n_se_obs >= 100 and evaluable_se_fams_cnt >= 15
                if cov_adj_se:
                    cov_d_se = {g: math.log1p(gene_total_affinity.get(g, 0.0)) for g in se_observed_genes}
                    cov_e_se = (
                        {g: float(pooled_ave_log2_by_gene[g]) for g in se_observed_genes}
                        if pooled_ave_log2_by_gene is not None
                        else {g: math.log2(control_measured_tpm[g] + 1.0) for g in se_observed_genes}
                    )
                    mean_d_se = math.fsum(cov_d_se.values()) / n_se_obs
                    mean_e_se = math.fsum(cov_e_se.values()) / n_se_obs
                    s11_se = math.fsum((cov_d_se[g] - mean_d_se) ** 2 for g in se_observed_genes) + 1e-6
                    s22_se = math.fsum((cov_e_se[g] - mean_e_se) ** 2 for g in se_observed_genes) + 1e-6
                    s12_se = math.fsum((cov_d_se[g] - mean_d_se) * (cov_e_se[g] - mean_e_se) for g in se_observed_genes)
                    det_se = s11_se * s22_se - s12_se * s12_se
                    cov_d_se_centered = [cov_d_se[g] - mean_d_se for g in se_observed_genes]
                    cov_e_se_centered = [cov_e_se[g] - mean_e_se for g in se_observed_genes]
                else:
                    s11_se = 1.0
                    s22_se = 1.0
                    s12_se = 0.0
                    det_se = 0.0
                    cov_d_se_centered = []
                    cov_e_se_centered = []

                def _deconfound_unclipped_se_lfc(raw_se_y: list[float]) -> tuple[list[float], float]:
                    my_s = math.fsum(raw_se_y) / max(1, n_se_obs)
                    if cov_adj_se and det_se > 1e-9:
                        s1y_s = math.fsum(cov_d_se_centered[i] * (raw_se_y[i] - my_s) for i in range(n_se_obs))
                        s2y_s = math.fsum(cov_e_se_centered[i] * (raw_se_y[i] - my_s) for i in range(n_se_obs))
                        b1_s = (s22_se * s1y_s - s12_se * s2y_s) / det_se
                        b2_s = (s11_se * s2y_s - s12_se * s1y_s) / det_se
                        u_s = [
                            (raw_se_y[i] - my_s) - b1_s * cov_d_se_centered[i] - b2_s * cov_e_se_centered[i]
                            for i in range(n_se_obs)
                        ]
                    else:
                        u_s = [raw_se_y[i] - my_s for i in range(n_se_obs)]
                    return u_s, math.fsum(u_s)

                def _preprocess_se_lfc_list(raw_se_y: list[float]) -> tuple[list[float], float, float]:
                    r_s, _ = _deconfound_unclipped_se_lfc(raw_se_y)
                    if n_se_obs >= 100:
                        r_med_s = _ec._median_float(r_s)
                        r_mad_s = max(1.4826 * _ec._median_float([abs(v - r_med_s) for v in r_s]), 0.12)
                        hb_s = 3.2 * r_mad_s
                        r_s = [max(-hb_s, min(hb_s, v - r_med_s)) for v in r_s]
                    r_sum_s = math.fsum(r_s)
                    raw_var_s = math.fsum(v * v for v in r_s) / max(1, n_se_obs - 1) if n_se_obs >= 2 else 0.04
                    return r_s, r_sum_s, raw_var_s

                se_r_list, pop_res_sum, se_obs_var = _preprocess_se_lfc_list([obs_lfc[g] for g in se_observed_genes])
                pop_res_lfc = {se_observed_genes[i]: se_r_list[i] for i in range(n_se_obs)}
                se_u_list, pop_unclip_sum = _deconfound_unclipped_se_lfc([obs_lfc[g] for g in se_observed_genes])
                pop_unclip_res_lfc = {se_observed_genes[i]: se_u_list[i] for i in range(n_se_obs)}
                if paired_donor_order and per_donor_raw_lfc_by_donor:
                    pop_per_donor_res_by_donor = {}
                    for uk in paired_donor_order:
                        d_se_l, d_se_sum = _deconfound_unclipped_se_lfc(
                            [per_donor_raw_lfc_by_donor[uk][g] for g in se_observed_genes]
                        )
                        pop_per_donor_res_by_donor[uk] = (
                            {se_observed_genes[i]: d_se_l[i] for i in range(n_se_obs)},
                            d_se_sum,
                        )
                if random_effects_lfc_by_gene is not None:
                    re_se_l, pop_re_res_sum = _deconfound_unclipped_se_lfc(
                        [random_effects_lfc_by_gene[g] for g in se_observed_genes]
                    )
                    pop_re_res_lfc = {se_observed_genes[i]: re_se_l[i] for i in range(n_se_obs)}
                if lodo_raw_lfc_by_dropped_donor:
                    pop_lodo_res_by_dropped_donor = {}
                    for uk_drop, lodo_raw_map in lodo_raw_lfc_by_dropped_donor.items():
                        ld_se_l, ld_se_sum = _deconfound_unclipped_se_lfc(
                            [lodo_raw_map[g] for g in se_observed_genes]
                        )
                        pop_lodo_res_by_dropped_donor[uk_drop] = (
                            {se_observed_genes[i]: ld_se_l[i] for i in range(n_se_obs)},
                            ld_se_sum,
                        )
                sigma_bio_sq_obs = max(0.0, se_obs_var - med_obs_se_sq)
            else:
                sigma_bio_sq_obs = max(0.0, obs_raw_r_var - med_obs_se_sq)
        else:
            med_obs_se = 0.0
            obs_se_sq_vec = {}
            tot_obs_se_sq = 0.0
            med_obs_se_sq = 0.0
            sigma_bio_sq_obs = obs_raw_r_var

        has_camera_ref = bool(
            replicate_std_residuals is not None
            and estimable_treatment_contrast
            and has_obs_se
            and len(se_observed_genes) == n_g
        )
        mod_t_by_gene: dict[str, float] = {}
        mod_t_sum = 0.0
        mod_t_sq_sum = 0.0
        if has_camera_ref:
            for g in common_genes:
                tv = obs_lfc[g] / max(1e-6, obs_se_vec[g])
                mod_t_by_gene[g] = tv
                mod_t_sum += tv
                mod_t_sq_sum += tv * tv

        is_summary_se_mode = (population_inference_status == "estimable_from_summary_se_conditional_on_rho")
        rho_grid = (0.0, 0.01, 0.05)
        raw_obs_mean_all = math.fsum(obs_lfc[g] for g in common_genes) / float(max(1, n_g))
        raw_obs_cent_by_gene = {g: obs_lfc[g] - raw_obs_mean_all for g in common_genes}
        raw_obs_ss_all = math.fsum(v * v for v in raw_obs_cent_by_gene.values())

        raw_cands: list[dict[str, Any]] = []
        for f_idx, fam in enumerate(evaluable_fams):
            tlist = family_targets[fam]
            members = family_to_members[fam]
            rep_mirna = max(members, key=lambda m: (base_weights.get(m, 0.0), -len(m), m))
            fam_weight_sum = sum(max(0.0, base_weights.get(m, 0.0)) for m in members)
            fam_share = fam_weight_sum / total_base
            expressed_members = sorted(
                [m for m in members if base_weights.get(m, 0.0) > 0],
                key=lambda m: (-base_weights.get(m, 0.0), m),
            )
            if expressed_members and fam_weight_sum > 0:
                expressed_summary = "; ".join(
                    f"{m} ({base_weights.get(m, 0.0) / fam_weight_sum * 100.0:.0f}%)"
                    for m in expressed_members[:6]
                )
                baseline_mirna_status = "detected_positive_at_baseline"
            elif any(m in raw_base_weights for m in members):
                expressed_summary = "measured_zero_at_baseline"
                baseline_mirna_status = "measured_zero_at_baseline"
            else:
                expressed_summary = "unmeasured_in_baseline_panel"
                baseline_mirna_status = "unmeasured_in_baseline_panel"
            candidate_isoforms_str = "; ".join(members[:8]) + ("..." if len(members) > 8 else "")
            identifiability = "unique_mature_mirna" if len(members) == 1 else "seed_family_level_only"

            # Zero-equilibrium static TargetScan WCS Pearson t-score on identical common_genes & candidate targets
            st_sum_x = math.fsum(aff_st for _, aff_st, _ in tlist)
            st_sum_x2 = math.fsum(aff_st * aff_st for _, aff_st, _ in tlist)
            st_x_mean = st_sum_x / float(max(1, n_g))
            st_x_ss = max(0.0, st_sum_x2 - float(n_g) * st_x_mean * st_x_mean)
            if st_x_ss > 1e-15 and raw_obs_ss_all > 1e-15 and n_g >= 4:
                st_xy_cov = math.fsum(aff_st * raw_obs_cent_by_gene[g_st] for g_st, aff_st, _ in tlist)
                st_r = max(-0.999999, min(0.999999, st_xy_cov / math.sqrt(st_x_ss * raw_obs_ss_all)))
                st_t_pos = st_r * math.sqrt(max(1.0, float(n_g - 2)) / max(1e-12, 1.0 - st_r * st_r))
            else:
                st_t_pos = 0.0
            static_wcs_z_gain = -st_t_pos
            static_wcs_z_loss = st_t_pos

            targ_unweighted_sum = math.fsum(res_lfc[g] for g, _, _ in tlist)
            targ_unclip_sum = math.fsum(unclip_res_lfc[g] for g, _, _ in tlist)
            n_bg = max(1, n_g - len(tlist))
            use_bg = n_g > len(tlist) + 2
            bg_mean = (total_res_sum - targ_unweighted_sum) / float(n_bg) if use_bg else 0.0
            unclip_bg_mean = (total_unclip_sum - targ_unclip_sum) / float(n_bg) if use_bg else 0.0
            bg_inv = (1.0 / float(n_bg)) if use_bg else 0.0

            w_up_l1 = 0.0
            w_up_l2 = 0.0
            dot_up = 0.0
            unclip_dot_up = 0.0
            w_down_l1 = 0.0
            w_down_l2 = 0.0
            dot_down = 0.0
            unclip_dot_down = 0.0
            w_gain_list: list[tuple[str, float]] = []
            w_loss_list: list[tuple[str, float]] = []
            target_shifts: list[tuple[str, float, float]] = []
            tot_aff_kappa = 0.0
            se_obs_aff_kappa = 0.0
            se_obs_tlist: list[tuple[str, float, int]] = []
            for gene, aff, sites in tlist:
                y = res_lfc[gene] - bg_mean
                y_phys = unclip_res_lfc[gene] - unclip_bg_mean
                tau_e = enrich_tau.get(gene, 1.0)
                kappa = 1.0 + 0.15 * min(3, sites - 1)
                ak_val = aff * kappa
                tot_aff_kappa += ak_val
                if gene in se_observed_set:
                    se_obs_aff_kappa += ak_val
                    se_obs_tlist.append((gene, aff, sites))
                r_g = max(1.0, float(correction_r.get(gene, 1.0)))
                w_gain = (ak_val * tau_e) / math.sqrt(r_g)
                w_up_l1 += w_gain
                w_up_l2 += w_gain * w_gain
                dot_up += w_gain * (-y)
                unclip_dot_up += w_gain * (-y_phys)
                w_gain_list.append((gene, w_gain))

                w_loss = (ak_val * tau_e) * math.sqrt(r_g)
                w_down_l1 += w_loss
                w_down_l2 += w_loss * w_loss
                dot_down += w_loss * y
                unclip_dot_down += w_loss * y_phys
                w_loss_list.append((gene, w_loss))
                target_shifts.append((gene, y_phys, ak_val))

            # 1) Within-profile target-enrichment Z-score (exact variance sigma^2 * [sum w_i^2 + (sum w_i)^2 / n_bg])
            gw_up = (w_up_l2 / (w_up_l1 * w_up_l1)) if w_up_l1 > 1e-12 else 1.0
            gw_dn = (w_down_l2 / (w_down_l1 * w_down_l1)) if w_down_l1 > 1e-12 else 1.0
            enrich_sd_up = eff_std_val * math.sqrt(max(1e-12, w_up_l2 + (w_up_l1 * w_up_l1) * bg_inv))
            enrich_sd_dn = eff_std_val * math.sqrt(max(1e-12, w_down_l2 + (w_down_l1 * w_down_l1) * bg_inv))
            enrich_z_gain_raw = dot_up / enrich_sd_up
            enrich_z_loss_raw = dot_down / enrich_sd_dn

            winsor_shift_gain = -(dot_up / max(1e-12, w_up_l1))
            winsor_shift_loss = dot_down / max(1e-12, w_down_l1)
            mean_shift_gain = -(unclip_dot_up / max(1e-12, w_up_l1))
            mean_shift_loss = unclip_dot_down / max(1e-12, w_down_l1)

            # Per-family SE coverage & population estimability gate (Section 2: never impute missing SEs!)
            se_obs_targets_cnt = len(se_obs_tlist)
            se_obs_weight_share = (se_obs_aff_kappa / tot_aff_kappa) if tot_aff_kappa > 0.0 else 0.0
            bg_se_obs_cnt = max(0, len(se_observed_genes) - se_obs_targets_cnt)
            bg_se_cov_pct = (100.0 * bg_se_obs_cnt / float(n_bg)) if n_g > len(tlist) else 100.0
            if not estimable_treatment_contrast or not has_obs_se:
                fam_pop_estimable = False
            elif is_summary_se_mode:
                fam_pop_estimable = bool(
                    se_obs_targets_cnt >= min_target_threshold
                    and se_obs_weight_share >= 0.50 - 1e-9
                    and bg_se_obs_cnt >= min(10, n_bg)
                    and bg_se_cov_pct >= 20.0 - 1e-9
                )
            else:
                fam_pop_estimable = bool(se_obs_targets_cnt >= min_target_threshold and bg_se_obs_cnt >= 1)

            # Build SE-observed population weights & shifts strictly over `se_obs_tlist` and SE-observed background genes
            w_pop_gain_list: list[tuple[str, float]] = []
            w_pop_loss_list: list[tuple[str, float]] = []
            se_obs_target_shifts: list[tuple[str, float, float]] = []
            w_pop_up_l1 = 0.0
            w_pop_up_l2 = 0.0
            w_pop_dn_l1 = 0.0
            w_pop_dn_l2 = 0.0
            pop_dot_up = 0.0
            pop_dot_dn = 0.0
            pop_unclip_dot_up = 0.0
            pop_unclip_dot_dn = 0.0
            use_bg_pop = len(se_observed_genes) > se_obs_targets_cnt + 2
            n_bg_pop = max(1, bg_se_obs_cnt)
            bg_inv_pop = (1.0 / float(n_bg_pop)) if use_bg_pop else 0.0
            if fam_pop_estimable:
                targ_se_res_sum = math.fsum(pop_res_lfc[g_s] for g_s, _, _ in se_obs_tlist)
                targ_se_unclip_sum = math.fsum(pop_unclip_res_lfc[g_s] for g_s, _, _ in se_obs_tlist)
                bg_mean_pop = (pop_res_sum - targ_se_res_sum) / float(n_bg_pop) if use_bg_pop else 0.0
                unclip_bg_mean_pop = (pop_unclip_sum - targ_se_unclip_sum) / float(n_bg_pop) if use_bg_pop else 0.0
                for g_s, aff_s, sites_s in se_obs_tlist:
                    y_s = pop_res_lfc[g_s] - bg_mean_pop
                    y_phys_s = pop_unclip_res_lfc[g_s] - unclip_bg_mean_pop
                    tau_p = precision_tau[g_s]
                    kap_s = 1.0 + 0.15 * min(3, sites_s - 1)
                    ak_s = aff_s * kap_s
                    rg_s = max(1.0, float(correction_r.get(g_s, 1.0)))
                    wg_p = (ak_s * tau_p) / math.sqrt(rg_s)
                    wl_p = (ak_s * tau_p) * math.sqrt(rg_s)
                    w_pop_up_l1 += wg_p
                    w_pop_up_l2 += wg_p * wg_p
                    pop_dot_up += wg_p * (-y_s)
                    pop_unclip_dot_up += wg_p * (-y_phys_s)
                    w_pop_gain_list.append((g_s, wg_p))
                    w_pop_dn_l1 += wl_p
                    w_pop_dn_l2 += wl_p * wl_p
                    pop_dot_dn += wl_p * y_s
                    pop_unclip_dot_dn += wl_p * y_phys_s
                    w_pop_loss_list.append((g_s, wl_p))
                    se_obs_target_shifts.append((g_s, y_phys_s, ak_s))
            gw_pop_up = (w_pop_up_l2 / (w_pop_up_l1 * w_pop_up_l1)) if w_pop_up_l1 > 1e-12 else 1.0
            gw_pop_dn = (w_pop_dn_l2 / (w_pop_dn_l1 * w_pop_dn_l1)) if w_pop_dn_l1 > 1e-12 else 1.0
            pop_shift_gain_signed = pop_dot_up / max(1e-12, w_pop_up_l1)
            pop_shift_loss_signed = pop_dot_dn / max(1e-12, w_pop_dn_l1)
            pop_mean_shift_gain = -(pop_unclip_dot_up / max(1e-12, w_pop_up_l1))
            pop_mean_shift_loss = pop_unclip_dot_dn / max(1e-12, w_pop_dn_l1)
            se_obs_concordant_gain = sum(1 for t in se_obs_target_shifts if t[1] < -0.05)
            se_obs_concordant_loss = sum(1 for t in se_obs_target_shifts if t[1] > 0.05)

            # 2) Sample / Population Z-score propagating replicate residual VIF and absolute measurement SE_g^2
            def _calc_camera_vif_and_rho(w_pairs: list[tuple[str, float]], wl1: float, wl2: float) -> tuple[float, float]:
                if wl1 <= 1e-12 or len(w_pairs) < 3:
                    return 1.0, 0.0
                gamma_w = wl2 / (wl1 * wl1)
                if gamma_w >= 0.999:
                    return 1.0, 0.0
                if replicate_std_residuals is not None:
                    n_rep_cols = len(next(iter(replicate_std_residuals.values())))
                    if n_rep_cols < 1:
                        return 1.0, 0.0
                    u_cols = [0.0] * n_rep_cols
                    for g_k, w_val in w_pairs:
                        wnorm = w_val / wl1
                        rvec = replicate_std_residuals[g_k]
                        for c_i in range(n_rep_cols):
                            u_cols[c_i] += wnorm * rvec[c_i]
                    var_u = math.fsum(u * u for u in u_cols) / float(n_rep_cols)
                    rho_bar = max(0.0, min(0.99, (var_u - gamma_w) / max(1e-6, 1.0 - gamma_w)))
                    return max(1.0, 1.0 + ((1.0 / max(1e-6, gamma_w)) - 1.0) * rho_bar), rho_bar
                if is_summary_se_mode:
                    rho_a = assumed_inter_gene_corr
                    return max(1.0, 1.0 + ((1.0 / max(1e-6, gamma_w)) - 1.0) * rho_a), rho_a
                return 1.0, 0.0

            def _pop_z_for_rho(
                signed_shift: float,
                w_pairs: list[tuple[str, float]],
                wl1: float,
                gw: float,
                vif_val: float,
                rho_val: float,
            ) -> float:
                if wl1 <= 1e-12 or not fam_pop_estimable:
                    return 0.0
                sum_se2_t = math.fsum(obs_se_sq_vec[g_k] for g_k, _ in w_pairs)
                bg_se2 = max(0.0, tot_obs_se_sq - sum_se2_t) / float(n_bg_pop * n_bg_pop) if use_bg_pop else 0.0
                mv = (
                    (1.0 - rho_val) * math.fsum(((w_v / wl1) ** 2) * obs_se_sq_vec[g_k] for g_k, w_v in w_pairs)
                    + rho_val * (math.fsum((w_v / wl1) * obs_se_vec[g_k] for g_k, w_v in w_pairs) ** 2)
                    + bg_se2
                )
                sd_tot = math.sqrt(max(1e-12, sigma_bio_sq_obs * (gw * vif_val + bg_inv_pop) + mv))
                return signed_shift / sd_tot

            if fam_pop_estimable:
                camera_vif_up, rho_eff_up = _calc_camera_vif_and_rho(w_pop_gain_list, w_pop_up_l1, w_pop_up_l2)
                camera_vif_dn, rho_eff_dn = _calc_camera_vif_and_rho(w_pop_loss_list, w_pop_dn_l1, w_pop_dn_l2)
                z_pop_gain_raw = _pop_z_for_rho(pop_shift_gain_signed, w_pop_gain_list, w_pop_up_l1, gw_pop_up, camera_vif_up, rho_eff_up)
                z_pop_loss_raw = _pop_z_for_rho(pop_shift_loss_signed, w_pop_loss_list, w_pop_dn_l1, gw_pop_dn, camera_vif_dn, rho_eff_dn)
            else:
                camera_vif_up, rho_eff_up = 1.0, 0.0
                camera_vif_dn, rho_eff_dn = 1.0, 0.0
                if exchangeable_allocations_allowed and population_inference_status == "pseudoreplicated_single_unit_per_group":
                    sigma_desc_sq = max(0.0144, obs_raw_r_var)
                    sd_desc_u = math.sqrt(max(1e-12, sigma_desc_sq * (gw_up + bg_inv)))
                    sd_desc_d = math.sqrt(max(1e-12, sigma_desc_sq * (gw_dn + bg_inv)))
                    z_pop_gain_raw = (dot_up / max(1e-12, w_up_l1)) / sd_desc_u
                    z_pop_loss_raw = (dot_down / max(1e-12, w_down_l1)) / sd_desc_d
                else:
                    z_pop_gain_raw = enrich_z_gain_raw
                    z_pop_loss_raw = enrich_z_loss_raw

            rho_z_by_val: dict[float, tuple[float, float]] = {}
            if is_summary_se_mode and fam_pop_estimable:
                for rv in rho_grid:
                    vif_u_r = max(1.0, 1.0 + ((1.0 / max(1e-6, gw_pop_up)) - 1.0) * rv) if gw_pop_up < 0.999 else 1.0
                    vif_d_r = max(1.0, 1.0 + ((1.0 / max(1e-6, gw_pop_dn)) - 1.0) * rv) if gw_pop_dn < 0.999 else 1.0
                    rho_z_by_val[rv] = (
                        _pop_z_for_rho(pop_shift_gain_signed, w_pop_gain_list, w_pop_up_l1, gw_pop_up, vif_u_r, rv),
                        _pop_z_for_rho(pop_shift_loss_signed, w_pop_loss_list, w_pop_dn_l1, gw_pop_dn, vif_d_r, rv),
                    )

            # 3) Internal CAMERA-style unweighted moderated-t reference (`df = min(residual_df, G - 2)` per limma::geneset-camera.R)
            cam_ref_t_gain: float | None = None
            cam_ref_t_loss: float | None = None
            cam_ref_p_gain: float | None = None
            cam_ref_p_loss: float | None = None
            cam_ref_vif: float | None = None
            cam_ref_df: int | None = None
            if has_camera_ref and replicate_std_residuals is not None and n_g > len(tlist) + 2:
                m1 = len(tlist)
                m2 = n_g - m1
                sum_t1 = math.fsum(mod_t_by_gene[g_k] for g_k, _, _ in tlist)
                sum_t1_sq = math.fsum(mod_t_by_gene[g_k] * mod_t_by_gene[g_k] for g_k, _, _ in tlist)
                mean_t1 = sum_t1 / float(m1)
                sum_t2 = mod_t_sum - sum_t1
                sum_t2_sq = max(0.0, mod_t_sq_sum - sum_t1_sq)
                mean_t2 = sum_t2 / float(m2)
                ss1 = max(0.0, sum_t1_sq - float(m1) * mean_t1 * mean_t1)
                ss2 = max(0.0, sum_t2_sq - float(m2) * mean_t2 * mean_t2)
                s_pool_sq = max(1e-8, (ss1 + ss2) / float(max(1, n_g - 2)))
                n_rep_c = len(next(iter(replicate_std_residuals.values())))
                if m1 >= 2 and n_rep_c >= 1:
                    ubar_c = [0.0] * n_rep_c
                    inv_m1 = 1.0 / float(m1)
                    for g_k, _, _ in tlist:
                        rv_c = replicate_std_residuals[g_k]
                        for c_i in range(n_rep_c):
                            ubar_c[c_i] += inv_m1 * rv_c[c_i]
                    var_ubar = math.fsum(u * u for u in ubar_c) / float(n_rep_c)
                    rho_cam = max(0.0, min(0.99, (float(m1) * var_ubar - 1.0) / float(m1 - 1)))
                    vif_cam = 1.0 + float(m1 - 1) * rho_cam
                else:
                    vif_cam = 1.0
                se_cam = math.sqrt(s_pool_sq * (vif_cam / float(m1) + 1.0 / float(m2)))
                delta_cam = mean_t1 - mean_t2
                cam_df = min(max(1, int(design_residual_df or 1)), max(1, n_g - 2))
                cam_ref_df = cam_df
                cam_ref_t_gain = (-delta_cam) / max(1e-9, se_cam)
                cam_ref_t_loss = delta_cam / max(1e-9, se_cam)
                cam_ref_p_gain = _student_t_upper_tail_p(cam_ref_t_gain, cam_df)
                cam_ref_p_loss = _student_t_upper_tail_p(cam_ref_t_loss, cam_df)
                cam_ref_vif = round(vif_cam, 4)

            # 4) Per-donor target shifts & active-estimator Leave-One-Donor-Out (LODO) sign-flip check (Section 5A)
            donor_shifts_gain: dict[str, float] = {}
            donor_shifts_loss: dict[str, float] = {}
            lodo_shifts_gain: dict[str, float] = {}
            lodo_shifts_loss: dict[str, float] = {}
            re_shift_gain: float | None = None
            re_shift_loss: float | None = None
            use_pop_sub = bool(fam_pop_estimable and w_pop_up_l1 > 1e-12 and w_pop_dn_l1 > 1e-12)
            w_act_gain = w_pop_gain_list if use_pop_sub else w_gain_list
            w_act_loss = w_pop_loss_list if use_pop_sub else w_loss_list
            w_act_up_l1 = w_pop_up_l1 if use_pop_sub else w_up_l1
            w_act_dn_l1 = w_pop_dn_l1 if use_pop_sub else w_down_l1
            act_tlist = se_obs_tlist if use_pop_sub else tlist
            act_n_bg = n_bg_pop if use_pop_sub else n_bg
            act_use_bg = use_bg_pop if use_pop_sub else use_bg
            act_donor_res = pop_per_donor_res_by_donor if use_pop_sub else per_donor_res_by_donor
            act_lodo_res = pop_lodo_res_by_dropped_donor if use_pop_sub else lodo_res_by_dropped_donor
            act_re_res = pop_re_res_lfc if use_pop_sub else re_res_lfc
            act_re_sum = pop_re_res_sum if use_pop_sub else re_res_sum
            if act_donor_res and w_act_up_l1 > 1e-12 and w_act_dn_l1 > 1e-12:
                for uk in paired_donor_order:
                    d_map, d_sum = act_donor_res[uk]
                    d_tsum = math.fsum(d_map[g_k] for g_k, _, _ in act_tlist)
                    d_bg = (d_sum - d_tsum) / float(act_n_bg) if act_use_bg else 0.0
                    donor_shifts_gain[uk] = math.fsum(w_v * (d_map[g_k] - d_bg) for g_k, w_v in w_act_gain) / w_act_up_l1
                    donor_shifts_loss[uk] = math.fsum(w_v * (d_map[g_k] - d_bg) for g_k, w_v in w_act_loss) / w_act_dn_l1
            if act_lodo_res and w_act_up_l1 > 1e-12 and w_act_dn_l1 > 1e-12:
                for uk_drop, (ld_map, ld_sum) in act_lodo_res.items():
                    ld_tsum = math.fsum(ld_map[g_k] for g_k, _, _ in act_tlist)
                    ld_bg = (ld_sum - ld_tsum) / float(act_n_bg) if act_use_bg else 0.0
                    lodo_shifts_gain[uk_drop] = math.fsum(w_v * (ld_map[g_k] - ld_bg) for g_k, w_v in w_act_gain) / w_act_up_l1
                    lodo_shifts_loss[uk_drop] = math.fsum(w_v * (ld_map[g_k] - ld_bg) for g_k, w_v in w_act_loss) / w_act_dn_l1
            if act_re_res is not None and w_act_up_l1 > 1e-12 and w_act_dn_l1 > 1e-12:
                re_tsum = math.fsum(act_re_res[g_k] for g_k, _, _ in act_tlist)
                re_bg = (act_re_sum - re_tsum) / float(act_n_bg) if act_use_bg else 0.0
                re_shift_gain = math.fsum(w_v * (act_re_res[g_k] - re_bg) for g_k, w_v in w_act_gain) / w_act_up_l1
                re_shift_loss = math.fsum(w_v * (act_re_res[g_k] - re_bg) for g_k, w_v in w_act_loss) / w_act_dn_l1

            perm_p_gain: float | None = None
            perm_p_loss: float | None = None
            pz_g_list = perm_z_gain_by_fam[f_idx]
            pz_l_list = perm_z_loss_by_fam[f_idx]
            if exchangeable_allocations_allowed and pz_g_list and w_act_up_l1 > 1e-12 and w_act_dn_l1 > 1e-12:
                exceed_g = sum(1 for pzv in pz_g_list if pzv >= z_pop_gain_raw - 1e-9)
                exceed_l = sum(1 for pzv in pz_l_list if pzv >= z_pop_loss_raw - 1e-9)
                n_dist_eval = len(pz_g_list) + 1
                perm_p_gain = (exceed_g + 1.0) / float(n_dist_eval)
                perm_p_loss = (exceed_l + 1.0) / float(n_dist_eval)

            raw_cands.append(
                {
                    "fam": fam,
                    "members": members,
                    "rep_mirna": rep_mirna,
                    "fam_share": fam_share,
                    "expressed_summary": expressed_summary,
                    "baseline_mirna_status": baseline_mirna_status,
                    "candidate_isoforms_str": candidate_isoforms_str,
                    "identifiability": identifiability,
                    "tlist_len": len(tlist),
                    "fam_pop_estimable": fam_pop_estimable,
                    "se_obs_targets_cnt": se_obs_targets_cnt,
                    "se_obs_weight_share": se_obs_weight_share,
                    "bg_se_obs_cnt": bg_se_obs_cnt,
                    "bg_se_cov_pct": bg_se_cov_pct,
                    "camera_vif_up": round(camera_vif_up, 4),
                    "camera_vif_dn": round(camera_vif_dn, 4),
                    "enrich_z_gain_raw": enrich_z_gain_raw,
                    "enrich_z_loss_raw": enrich_z_loss_raw,
                    "static_wcs_z_gain": static_wcs_z_gain,
                    "static_wcs_z_loss": static_wcs_z_loss,
                    "z_pop_gain_raw": z_pop_gain_raw,
                    "z_pop_loss_raw": z_pop_loss_raw,
                    "rho_z_by_val": rho_z_by_val,
                    "cam_ref_t_gain": cam_ref_t_gain,
                    "cam_ref_t_loss": cam_ref_t_loss,
                    "cam_ref_p_gain": cam_ref_p_gain,
                    "cam_ref_p_loss": cam_ref_p_loss,
                    "cam_ref_vif": cam_ref_vif,
                    "cam_ref_df": cam_ref_df,
                    "donor_shifts_gain": donor_shifts_gain,
                    "donor_shifts_loss": donor_shifts_loss,
                    "lodo_shifts_gain": lodo_shifts_gain,
                    "lodo_shifts_loss": lodo_shifts_loss,
                    "re_shift_gain": re_shift_gain,
                    "re_shift_loss": re_shift_loss,
                    "perm_p_gain": perm_p_gain,
                    "perm_p_loss": perm_p_loss,
                    "mean_shift_gain": mean_shift_gain,
                    "mean_shift_loss": mean_shift_loss,
                    "pop_mean_shift_gain": pop_mean_shift_gain,
                    "pop_mean_shift_loss": pop_mean_shift_loss,
                    "se_obs_concordant_gain": se_obs_concordant_gain,
                    "se_obs_concordant_loss": se_obs_concordant_loss,
                    "se_obs_target_shifts": se_obs_target_shifts,
                    "target_shifts": target_shifts,
                }
            )

        # Calibrate WITHIN-PROFILE enrichment Z-scores across families (for descriptive / competitive profile rank)
        if len(raw_cands) >= 30:
            gain_sorted = sorted(float(c["enrich_z_gain_raw"]) for c in raw_cands)
            loss_sorted = sorted(float(c["enrich_z_loss_raw"]) for c in raw_cands)
            n_pool = len(gain_sorted)
            med_gain = _ec._median_float(gain_sorted)
            med_loss = _ec._median_float(loss_sorted)
            q25_g = gain_sorted[int(0.25 * (n_pool - 1))]
            q75_g = gain_sorted[int(0.75 * (n_pool - 1))]
            q25_l = loss_sorted[int(0.25 * (n_pool - 1))]
            q75_l = loss_sorted[int(0.75 * (n_pool - 1))]
            ns_gain = max(1.0, (q75_g - q25_g) / 1.34898)
            ns_loss = max(1.0, (q75_l - q25_l) / 1.34898)
        elif len(raw_cands) >= 15:
            gain_pool = [float(c["enrich_z_gain_raw"]) for c in raw_cands]
            loss_pool = [float(c["enrich_z_loss_raw"]) for c in raw_cands]
            med_gain = _ec._median_float(gain_pool)
            med_loss = _ec._median_float(loss_pool)
            mad_gain = _ec._median_float([abs(z - med_gain) for z in gain_pool])
            mad_loss = _ec._median_float([abs(z - med_loss) for z in loss_pool])
            ns_gain = max(1.0, 1.4826 * mad_gain)
            ns_loss = max(1.0, 1.4826 * mad_loss)
        else:
            med_gain = 0.0
            med_loss = 0.0
            ns_gain = 1.0
            ns_loss = 1.0

        # Population Z-scores preserve absolute SE scale directly (never divided down when SE is large!)
        # Consistent `pop_ns = 1.0` across replicate AND summary-SE modes unless `empiricalNullCalibration == "iqr"` is explicitly requested.
        estimable_pop_cands = [c for c in raw_cands if bool(c["fam_pop_estimable"])]
        pop_ns_gain = 1.0
        pop_ns_loss = 1.0
        if (
            is_summary_se_mode
            and str(payload.get("empiricalNullCalibration") or "").strip().lower() == "iqr"
            and len(estimable_pop_cands) >= 30
        ):
            pg_sorted = sorted(float(c["z_pop_gain_raw"]) for c in estimable_pop_cands)
            pl_sorted = sorted(float(c["z_pop_loss_raw"]) for c in estimable_pop_cands)
            np_len = len(pg_sorted)
            pop_ns_gain = max(1.0, (pg_sorted[int(0.75 * (np_len - 1))] - pg_sorted[int(0.25 * (np_len - 1))]) / 1.34898)
            pop_ns_loss = max(1.0, (pl_sorted[int(0.75 * (np_len - 1))] - pl_sorted[int(0.25 * (np_len - 1))]) / 1.34898)

        # Finite-sample CAMERA/residual Student-t degrees of freedom (`min(df_res, G - 2)`) on replicate designs
        pop_t_df: int | None = None
        if not is_summary_se_mode and design_residual_df is not None and int(design_residual_df) >= 1:
            pop_t_df = min(max(1, int(design_residual_df)), max(1, n_g - 2))

        def _pop_upper_tail_p(z_stat: float) -> float:
            if pop_t_df is not None:
                return _student_t_upper_tail_p(z_stat, pop_t_df)
            return 0.5 * math.erfc(z_stat / math.sqrt(2.0))

        # Joint Multi-Family Competitive Ridge Deconvolution + Asymmetric Target Overlap & Residual Sandwich Covariance
        n_fams_eval = len(raw_cands)
        fam_target_sets: list[set[str]] = [
            {g_t for g_t, _, _ in family_targets[str(c["fam"])]} for c in raw_cands
        ]
        max_jaccard_by_idx: list[float] = [0.0] * n_fams_eval
        most_overlap_fam_by_idx: list[str] = [""] * n_fams_eval
        high_overlap_neighbors: list[list[tuple[int, float]]] = [[] for _ in range(n_fams_eval)]
        for i_f in range(n_fams_eval):
            ti = fam_target_sets[i_f]
            len_ti = len(ti)
            if len_ti == 0:
                continue
            for j_f in range(i_f + 1, n_fams_eval):
                tj = fam_target_sets[j_f]
                inter_ij = len(ti & tj)
                if inter_ij == 0:
                    continue
                union_ij = len_ti + len(tj) - inter_ij
                jac_ij = float(inter_ij) / float(max(1, union_ij))
                contain_i = float(inter_ij) / float(max(1, len_ti))
                contain_j = float(inter_ij) / float(max(1, len(tj)))
                if jac_ij > max_jaccard_by_idx[i_f]:
                    max_jaccard_by_idx[i_f] = jac_ij
                    most_overlap_fam_by_idx[i_f] = str(raw_cands[j_f]["fam"])
                if jac_ij > max_jaccard_by_idx[j_f]:
                    max_jaccard_by_idx[j_f] = jac_ij
                    most_overlap_fam_by_idx[j_f] = str(raw_cands[i_f]["fam"])
                ov_i_from_j = max(jac_ij, contain_i)
                ov_j_from_i = max(jac_ij, contain_j)
                if ov_i_from_j >= 0.30:
                    high_overlap_neighbors[i_f].append((j_f, ov_i_from_j))
                if ov_j_from_i >= 0.30:
                    high_overlap_neighbors[j_f].append((i_f, ov_j_from_i))

        joint_beta_by_idx: list[float | None] = [0.0] * n_fams_eval
        joint_diag_cov_by_idx: list[float] = [1.0] * n_fams_eval
        joint_sand_cov_by_idx: list[float] = [1.0] * n_fams_eval
        eq_group_id_by_idx: list[str] = [""] * n_fams_eval
        eq_group_members_by_idx: list[list[str]] = [[str(raw_cands[i]["fam"])] for i in range(n_fams_eval)]
        eq_group_idx_by_fam_idx: list[int] = list(range(n_fams_eval))
        eq_group_beta_by_grp: list[float | None] = []
        eq_group_dcov_by_grp: list[float] = []
        eq_group_scov_by_grp: list[float] = []
        eq_group_identifiable_by_grp: list[bool] = []
        eq_groups_members_idx: list[list[int]] = [[i] for i in range(n_fams_eval)]
        individual_identifiable_by_idx: list[bool] = [True] * n_fams_eval
        nullspace_dependent_by_idx: list[bool] = [False] * n_fams_eval
        unique_obs_targets_by_idx: list[int] = [0] * n_fams_eval
        unique_obs_weight_share_by_idx: list[float] = [1.0] * n_fams_eval
        residual_info_frac_by_idx: list[float] = [1.0] * n_fams_eval
        pre_reg_rank = n_fams_eval
        pre_reg_rank_deficient = False
        sand_alpha_cor = 0.0
        perm_cond_p_gain_by_idx: list[float | None] = [None] * n_fams_eval
        perm_cond_p_loss_by_idx: list[float | None] = [None] * n_fams_eval
        group_permutation_p: dict[tuple[int, str], float] = {}
        ridge_frac_deconv = 0.0
        if n_fams_eval >= 1:
            use_pop_deconv = bool(estimable_treatment_contrast and has_obs_se and len(se_observed_genes) >= 5)
            deconv_genes = se_observed_genes if use_pop_deconv else common_genes
            n_dg = len(deconv_genes)
            dg_to_i = {g_d: i_d for i_d, g_d in enumerate(deconv_genes)}
            if use_pop_deconv:
                s2_bio_d = max(1e-4, sigma_bio_sq_obs)
                w_dg = [1.0 / max(1e-6, s2_bio_d + obs_se_sq_vec[g_d]) for g_d in deconv_genes]
            else:
                s2_desc_d = max(0.0144, obs_raw_r_var)
                w_dg = [1.0 / s2_desc_d] * n_dg
            # Exact Frisch-Waugh-Lovell simultaneous WLS on unclipped `-obs_lfc` and Langmuir-saturated target columns
            # orthogonalized against `[1, cov_e]` (excluding aggregate `cov_d` because all F family columns are jointly in X!)
            neg_y_dg = [-float(obs_lfc[g_d]) for g_d in deconv_genes]
            sum_w_dg = max(1e-12, math.fsum(w_dg))
            has_cov_e_deconv = bool(cov_adj and cov_e)
            if has_cov_e_deconv:
                e_dg_raw = [float(cov_e[g_d]) for g_d in deconv_genes]
                we_mean = math.fsum(w_dg[i_d] * e_dg_raw[i_d] for i_d in range(n_dg)) / sum_w_dg
                e_cent_dg = [e_dg_raw[i_d] - we_mean for i_d in range(n_dg)]
                s_ee_w = math.fsum(w_dg[i_d] * e_cent_dg[i_d] * e_cent_dg[i_d] for i_d in range(n_dg))
                if s_ee_w <= 1e-9:
                    has_cov_e_deconv = False
                    e_cent_dg = []
                    s_ee_w = 0.0
            else:
                e_cent_dg = []
                s_ee_w = 0.0

            wy_mean = math.fsum(w_dg[i_d] * neg_y_dg[i_d] for i_d in range(n_dg)) / sum_w_dg
            b_ye = (
                math.fsum(w_dg[i_d] * e_cent_dg[i_d] * (neg_y_dg[i_d] - wy_mean) for i_d in range(n_dg)) / s_ee_w
                if has_cov_e_deconv
                else 0.0
            )
            neg_y_cent = [
                (neg_y_dg[i_d] - wy_mean) - (b_ye * e_cent_dg[i_d] if has_cov_e_deconv else 0.0)
                for i_d in range(n_dg)
            ]

            # Per-target mean-normalized Langmuir susceptibility columns (`ak_sat = ak_t / (0.25 + ak_t)`, `mean_{g in T_f} v_n == 1.0`)
            # + unpenalized W-projection orthogonal to `[1, cov_e]` with pre-regularization rank & Moore-Penrose audit.
            col_sparse: list[list[tuple[int, float]]] = []
            col_means: list[float] = []
            col_gammas: list[float] = []
            for c_f in raw_cands:
                fam_f = str(c_f["fam"])
                sp_f: list[tuple[int, float]] = []
                l1_f = 0.0
                for g_t, aff_t, sites_t in family_targets[fam_f]:
                    idx_dg = dg_to_i.get(g_t)
                    if idx_dg is None:
                        continue
                    ak_t = aff_t * (1.0 + 0.15 * min(3, sites_t - 1))
                    ak_sat = ak_t / (0.25 + ak_t)
                    sp_f.append((idx_dg, ak_sat))
                    l1_f += ak_sat
                if l1_f > 1e-12 and sp_f:
                    scale_f = float(len(sp_f)) / l1_f
                    sp_norm = [(idx_dg, ak_s * scale_f) for idx_dg, ak_s in sp_f]
                    mu_f = math.fsum(w_dg[idx_dg] * v_n for idx_dg, v_n in sp_norm) / sum_w_dg
                    gam_f = (
                        math.fsum(w_dg[idx_dg] * v_n * e_cent_dg[idx_dg] for idx_dg, v_n in sp_norm) / s_ee_w
                        if has_cov_e_deconv
                        else 0.0
                    )
                else:
                    sp_norm = []
                    mu_f = 0.0
                    gam_f = 0.0
                col_sparse.append(sp_norm)
                col_means.append(mu_f)
                col_gammas.append(gam_f)

            rhs_deconv = [
                math.fsum(w_dg[idx_dg] * v_n * neg_y_cent[idx_dg] for idx_dg, v_n in col_sparse[i_f])
                for i_f in range(n_fams_eval)
            ]
            gene_to_fam_weights: dict[int, list[tuple[int, float]]] = {}
            for i_f, sp_norm in enumerate(col_sparse):
                for idx_dg, v_n in sp_norm:
                    gene_to_fam_weights.setdefault(idx_dg, []).append((i_f, v_n))
            for i_f, sp_norm in enumerate(col_sparse):
                tot_w_sq_f = math.fsum(w_dg[idx_dg] * v_n * v_n for idx_dg, v_n in sp_norm)
                uniq_cnt_f = 0
                uniq_w_sq_f = 0.0
                for idx_dg, v_n in sp_norm:
                    if len(gene_to_fam_weights.get(idx_dg, ())) == 1:
                        uniq_cnt_f += 1
                        uniq_w_sq_f += w_dg[idx_dg] * v_n * v_n
                unique_obs_targets_by_idx[i_f] = uniq_cnt_f
                unique_obs_weight_share_by_idx[i_f] = (uniq_w_sq_f / tot_w_sq_f) if tot_w_sq_f > 1e-12 else 0.0
            gram_0 = [
                [
                    -sum_w_dg * col_means[i_f] * col_means[j_f]
                    - (s_ee_w * col_gammas[i_f] * col_gammas[j_f] if has_cov_e_deconv else 0.0)
                    for j_f in range(n_fams_eval)
                ]
                for i_f in range(n_fams_eval)
            ]
            for idx_dg, fw_list in gene_to_fam_weights.items():
                wg_val = w_dg[idx_dg]
                len_fw = len(fw_list)
                for a_i in range(len_fw):
                    fi, vi = fw_list[a_i]
                    w_vi = wg_val * vi
                    gram_0[fi][fi] += w_vi * vi
                    for b_i in range(a_i + 1, len_fw):
                        fj, vj = fw_list[b_i]
                        add_v = w_vi * vj
                        gram_0[fi][fj] += add_v
                        gram_0[fj][fi] += add_v

            # Correlated residual sandwich meat matrix Omega_b = (1 - alpha_cor) G0 + alpha_cor G_emp
            omega_b: list[list[float]] | None = None
            sqrt_w_dg = [math.sqrt(v_w) for v_w in w_dg]
            if (
                use_pop_deconv
                and replicate_std_residuals is not None
                and design_residual_df is not None
                and int(design_residual_df) >= 1
            ):
                df_sand = int(design_residual_df)
                sand_alpha_cor = max(0.0, float(df_sand - 2)) / float(df_sand + 6)
                if sand_alpha_cor > 0.0 and deconv_genes and deconv_genes[0] in replicate_std_residuals:
                    n_res_c = len(replicate_std_residuals[deconv_genes[0]])
                    if n_res_c >= 1:
                        sw_e_bar = [0.0] * n_res_c
                        sw_ecov_bar = [0.0] * n_res_c
                        for i_d, g_d in enumerate(deconv_genes):
                            sw_v = sqrt_w_dg[i_d]
                            ec_v = e_cent_dg[i_d] if has_cov_e_deconv else 0.0
                            er_g = replicate_std_residuals[g_d]
                            for j_r in range(n_res_c):
                                v_er = sw_v * er_g[j_r]
                                sw_e_bar[j_r] += v_er
                                if has_cov_e_deconv:
                                    sw_ecov_bar[j_r] += ec_v * v_er
                        u_f_mat: list[list[float]] = []
                        for i_f in range(n_fams_eval):
                            mu_i = col_means[i_f]
                            gam_i = col_gammas[i_f]
                            uf_row = [
                                -mu_i * sw_e_bar[j_r] - (gam_i * sw_ecov_bar[j_r] if has_cov_e_deconv else 0.0)
                                for j_r in range(n_res_c)
                            ]
                            for idx_dg, v_n in col_sparse[i_f]:
                                coef_u = sqrt_w_dg[idx_dg] * v_n
                                er_g = replicate_std_residuals[deconv_genes[idx_dg]]
                                for j_r in range(n_res_c):
                                    uf_row[j_r] += coef_u * er_g[j_r]
                            u_f_mat.append(uf_row)
                        inv_df_s = 1.0 / float(df_sand)
                        om_scale_0 = 1.0 - sand_alpha_cor
                        om_scale_1 = sand_alpha_cor * inv_df_s
                        omega_b = [[0.0] * n_fams_eval for _ in range(n_fams_eval)]
                        for i_f in range(n_fams_eval):
                            ui_r = u_f_mat[i_f]
                            for j_f in range(i_f, n_fams_eval):
                                uj_r = u_f_mat[j_f]
                                dot_u = math.fsum(ui_r[j_r] * uj_r[j_r] for j_r in range(n_res_c))
                                val_om = om_scale_0 * gram_0[i_f][j_f] + om_scale_1 * dot_u
                                omega_b[i_f][j_f] = val_om
                                omega_b[j_f][i_f] = val_om
            elif use_pop_deconv and is_summary_se_mode and assumed_inter_gene_corr > 0.0:
                rho_sand = max(0.0, min(0.95, float(assumed_inter_gene_corr)))
                sand_alpha_cor = 1.0
                sum_sw_dg = math.fsum(sqrt_w_dg)
                q_sand = [
                    math.fsum(sqrt_w_dg[idx_dg] * v_n for idx_dg, v_n in col_sparse[i_f]) - col_means[i_f] * sum_sw_dg
                    for i_f in range(n_fams_eval)
                ]
                omega_b = [
                    [
                        (1.0 - rho_sand) * gram_0[i_f][j_f] + rho_sand * q_sand[i_f] * q_sand[j_f]
                        for j_f in range(n_fams_eval)
                    ]
                    for i_f in range(n_fams_eval)
                ]

            # Step A (S-04 / P2-01): Order-invariant pre-regularization equivalence grouping + full-rank orthonormal subspace basis `B`
            # (`n_fams_eval x n_basis`) so:
            #   1) Near-collinear subspaces (`lambda <= 0.035`, `VIF >= ~28`, e.g. `T_3` matching `T_1 U T_2` on 99/100 genes)
            #      are merged into a joint equivalence group instead of falling into a false-negative black hole.
            #   2) Multi-dimensional equivalence groups (`r_g >= 2`, e.g. `T_3 = T_1 U T_2` of rank 2) retain ALL `r_g` basis
            #      directions in `g0_tilde`, preventing FWL leakage into overlapping neighbors AND detecting opposite-sign
            #      (`beta_1 = -0.8, beta_2 = +0.8`) multi-family activity via an `r_g`-df quadratic Wald statistic!
            d_norm_0 = [math.sqrt(max(0.0, gram_0[i_f][i_f])) for i_f in range(n_fams_eval)]
            eq_groups_members_idx, multi_collinear_member_set = _ec.cluster_collinear_eigen_subspaces(
                gram_0,
                [str(c["fam"]) for c in raw_cands],
                subspace_eig_tol=0.035,
            )
            n_grp = len(eq_groups_members_idx)
            for g_a, m_list in enumerate(eq_groups_members_idx):
                f_names_sorted = [str(raw_cands[idx_m]["fam"]) for idx_m in m_list]
                gid_str = " + ".join(f_names_sorted) if len(m_list) >= 2 else ""
                for idx_m in m_list:
                    eq_group_idx_by_fam_idx[idx_m] = g_a
                    eq_group_id_by_idx[idx_m] = gid_str
                    eq_group_members_by_idx[idx_m] = f_names_sorted

            grp_proj_weights, group_col_slices, _group_ranks = _ec.build_group_orthonormal_subspace_bases(
                gram_0,
                eq_groups_members_idx,
            )
            n_basis = len(grp_proj_weights)

            # P2-01: Re-estimate excess biological variance `s2_bio_post` AFTER projecting out candidate family columns
            # (never shrinking below declared per-gene `obs_se_sq_vec[g_d]`!), so strong true perturbations (`Delta = -2.0`)
            # do not inflate marginal `sigma_bio_sq_obs` by `37x`!
            post_reg_var_ratio = 1.0
            if use_pop_deconv and sigma_bio_sq_obs > 5e-4 and n_dg > n_basis + 5:
                y_u = list(neg_y_cent)
                if _ec.HAS_NUMPY and getattr(_ec.np, "linalg", None) is not None:
                    x_u_np = _ec.np.zeros((n_dg, n_fams_eval), dtype=_ec.np.float64)
                    for i_f, sp_f in enumerate(col_sparse):
                        for idx_dg, v_n in sp_f:
                            x_u_np[idx_dg, i_f] = v_n
                    y_u_np = _ec.np.asarray(y_u, dtype=_ec.np.float64)
                    xtx_u_np = x_u_np.T @ x_u_np
                    xty_u_np = x_u_np.T @ y_u_np
                    ev_u_np, vc_u_np = _ec.np.linalg.eigh(xtx_u_np)
                    max_ev_u = float(ev_u_np[-1]) if ev_u_np.size else 0.0
                    keep_u = ev_u_np > 1e-6 * max(1.0, max_ev_u)
                    rk_u = int(keep_u.sum())
                    if rk_u > 0:
                        proj_u_np = vc_u_np[:, keep_u].T @ xty_u_np
                        ss_reg_u = float((proj_u_np * proj_u_np / ev_u_np[keep_u]).sum())
                    else:
                        ss_reg_u = 0.0
                    ss_tot_u = float(_ec.np.dot(y_u_np, y_u_np))
                else:
                    xtx_u = [[0.0] * n_fams_eval for _ in range(n_fams_eval)]
                    xty_u = [math.fsum(v_n * y_u[idx_dg] for idx_dg, v_n in col_sparse[i_f]) for i_f in range(n_fams_eval)]
                    for idx_dg, fw_l in gene_to_fam_weights.items():
                        for a_i in range(len(fw_l)):
                            fi, vi = fw_l[a_i]
                            xtx_u[fi][fi] += vi * vi
                            for b_i in range(a_i + 1, len(fw_l)):
                                fj, vj = fw_l[b_i]
                                xtx_u[fi][fj] += vi * vj
                                xtx_u[fj][fi] += vi * vj
                    ev_u, vc_u = _ec.eigh_symmetric_dense(xtx_u)
                    max_ev_u = max(ev_u, default=0.0)
                    ss_reg_u = 0.0
                    rk_u = 0
                    for m_u, lam_u in enumerate(ev_u):
                        if lam_u > 1e-6 * max(1.0, max_ev_u):
                            rk_u += 1
                            proj_u = math.fsum(vc_u[i_f][m_u] * xty_u[i_f] for i_f in range(n_fams_eval))
                            ss_reg_u += (proj_u * proj_u) / lam_u
                    ss_tot_u = math.fsum(v * v for v in y_u)
                df_u = max(1, n_dg - (2 if has_cov_e_deconv else 1) - rk_u)
                mse_post_u = max(0.0, (ss_tot_u - ss_reg_u) / float(df_u))
                s2_bio_post = max(1e-4, mse_post_u - med_obs_se_sq)
                old_tot_scale = max(1e-6, s2_bio_d + med_obs_se_sq)
                new_tot_scale = max(max(1e-6, med_obs_se_sq + 1e-4), s2_bio_post + med_obs_se_sq)
                if new_tot_scale < 0.85 * old_tot_scale:
                    post_reg_var_ratio = max(1e-3, new_tot_scale / old_tot_scale)

            rank_tol_c0 = 1e-6
            if _ec.HAS_NUMPY and getattr(_ec.np, "linalg", None) is not None and n_basis > 0:
                p_b_np = _ec.np.zeros((n_basis, n_fams_eval), dtype=_ec.np.float64)
                for c_a, pwa in enumerate(grp_proj_weights):
                    for i_a, w_a in pwa:
                        p_b_np[c_a, i_a] = w_a
                g0_np = _ec.np.asarray(gram_0, dtype=_ec.np.float64)
                g0_t_np = p_b_np @ g0_np @ p_b_np.T
                g0_t_np = 0.5 * (g0_t_np + g0_t_np.T)
                rhs_t_np = p_b_np @ _ec.np.asarray(rhs_deconv, dtype=_ec.np.float64)
                rhs_tilde = [float(x) for x in rhs_t_np]
                if omega_b is not None:
                    om_t_np = p_b_np @ _ec.np.asarray(omega_b, dtype=_ec.np.float64) @ p_b_np.T
                    om_t_np = 0.5 * (om_t_np + om_t_np.T)
                    om_tilde = om_t_np.tolist()
                else:
                    om_tilde = None
                d_t_np = _ec.np.sqrt(_ec.np.maximum(0.0, _ec.np.diag(g0_t_np)))
                d_tilde = [float(x) for x in d_t_np]
                pos_d_mask = d_t_np > 1e-6
                inv_d_np = _ec.np.where(pos_d_mask, 1.0 / _ec.np.maximum(1e-12, d_t_np), 0.0)
                c0_t_np = _ec.np.clip((g0_t_np * inv_d_np[:, None]) * inv_d_np[None, :], -1.0, 1.0)
                _ec.np.fill_diagonal(c0_t_np, _ec.np.where(pos_d_mask, 1.0, 0.0))
                ev_c0_np, vc_c0_np = _ec.np.linalg.eigh(0.5 * (c0_t_np + c0_t_np.T))
                evals_c0 = [float(x) for x in ev_c0_np]
                evecs_c0 = vc_c0_np.tolist()
                pre_reg_rank = int((ev_c0_np > rank_tol_c0).sum())
                pre_reg_rank_deficient = bool(pre_reg_rank < n_fams_eval)
                keep_c0 = ev_c0_np > rank_tol_c0
                if bool(keep_c0.any()):
                    v_pos_c0 = vc_c0_np[:, keep_c0]
                    c0_pinv_np = (v_pos_c0 * (1.0 / ev_c0_np[keep_c0])[None, :]) @ v_pos_c0.T
                else:
                    c0_pinv_np = _ec.np.zeros((n_basis, n_basis), dtype=_ec.np.float64)
                g0_pinv_np = (c0_pinv_np * inv_d_np[:, None]) * inv_d_np[None, :]
                c0_tilde_pinv = c0_pinv_np.tolist()
                g0_tilde_pinv = g0_pinv_np.tolist()
                beta_basis_all = [float(x) for x in (g0_pinv_np @ rhs_t_np)]
            else:
                g0_tilde = [[0.0] * n_basis for _ in range(n_basis)]
                rhs_tilde = [0.0] * n_basis
                om_tilde = [[0.0] * n_basis for _ in range(n_basis)] if omega_b is not None else None
                for c_a in range(n_basis):
                    pwa = grp_proj_weights[c_a]
                    rhs_tilde[c_a] = math.fsum(w_a * rhs_deconv[i_a] for i_a, w_a in pwa)
                    for c_b in range(c_a, n_basis):
                        pwb = grp_proj_weights[c_b]
                        val_gt = math.fsum(
                            w_a * math.fsum(gram_0[i_a][i_b] * w_b for i_b, w_b in pwb)
                            for i_a, w_a in pwa
                        )
                        g0_tilde[c_a][c_b] = val_gt
                        g0_tilde[c_b][c_a] = val_gt
                        if om_tilde is not None and omega_b is not None:
                            val_ot = math.fsum(
                                w_a * math.fsum(omega_b[i_a][i_b] * w_b for i_b, w_b in pwb)
                                for i_a, w_a in pwa
                            )
                            om_tilde[c_a][c_b] = val_ot
                            om_tilde[c_b][c_a] = val_ot

                d_tilde = [math.sqrt(max(0.0, g0_tilde[c_a][c_a])) for c_a in range(n_basis)]
                c0_tilde = [[0.0] * n_basis for _ in range(n_basis)]
                for c_a in range(n_basis):
                    if d_tilde[c_a] <= 1e-6:
                        continue
                    c0_tilde[c_a][c_a] = 1.0
                    for c_b in range(c_a + 1, n_basis):
                        if d_tilde[c_b] <= 1e-6:
                            continue
                        c_ab = max(-1.0, min(1.0, g0_tilde[c_a][c_b] / (d_tilde[c_a] * d_tilde[c_b])))
                        c0_tilde[c_a][c_b] = c_ab
                        c0_tilde[c_b][c_a] = c_ab

                evals_c0, evecs_c0 = _ec.eigh_symmetric_dense(c0_tilde)
                pre_reg_rank = sum(1 for lam in evals_c0 if lam > rank_tol_c0)
                pre_reg_rank_deficient = bool(pre_reg_rank < n_fams_eval)

                c0_tilde_pinv = [[0.0] * n_basis for _ in range(n_basis)]
                for m_e, lam in enumerate(evals_c0):
                    if lam <= rank_tol_c0:
                        continue
                    inv_lam = 1.0 / lam
                    for c_a in range(n_basis):
                        va_scaled = evecs_c0[c_a][m_e] * inv_lam
                        row_cp = c0_tilde_pinv[c_a]
                        for c_b in range(c_a, n_basis):
                            val_cp = va_scaled * evecs_c0[c_b][m_e]
                            row_cp[c_b] += val_cp
                            if c_b != c_a:
                                c0_tilde_pinv[c_b][c_a] += val_cp

                g0_tilde_pinv = [[0.0] * n_basis for _ in range(n_basis)]
                for c_a in range(n_basis):
                    if d_tilde[c_a] <= 1e-6:
                        continue
                    inv_da = 1.0 / d_tilde[c_a]
                    for c_b in range(c_a, n_basis):
                        if d_tilde[c_b] <= 1e-6:
                            continue
                        val_gp = c0_tilde_pinv[c_a][c_b] * inv_da / d_tilde[c_b]
                        g0_tilde_pinv[c_a][c_b] = val_gp
                        g0_tilde_pinv[c_b][c_a] = val_gp

                beta_basis_all = [
                    math.fsum(g0_tilde_pinv[c_a][c_b] * rhs_tilde[c_b] for c_b in range(n_basis))
                    for c_a in range(n_basis)
                ]
            eq_group_wald_abs_z_by_grp: list[float] = [0.0] * n_grp
            eq_group_wald_q_by_grp: list[float] = [0.0] * n_grp
            eq_group_wald_df_by_grp: list[int] = [0] * n_grp

            for g_a, m_list in enumerate(eq_groups_members_idx):
                c_slice = group_col_slices[g_a]
                c0 = c_slice[0]
                null_sq_a = (
                    1.0
                    if d_tilde[c0] <= 1e-6
                    else math.fsum(evecs_c0[c0][m_e] ** 2 for m_e, lam in enumerate(evals_c0) if lam <= rank_tol_c0)
                )
                grp_id_ok = bool(null_sq_a <= 1e-4 and d_tilde[c0] > 1e-6)
                eq_group_identifiable_by_grp.append(grp_id_ok)
                gp_row = g0_tilde_pinv[c0]
                b_grp = beta_basis_all[c0] if grp_id_ok else None
                d_grp = max(1e-12, gp_row[c0] * post_reg_var_ratio)
                if om_tilde is not None and grp_id_ok:
                    s_grp = max(
                        1e-12,
                        math.fsum(
                            gp_row[k_a] * math.fsum(om_tilde[k_a][k_b] * gp_row[k_b] for k_b in range(n_basis))
                            for k_a in range(n_basis)
                        ),
                    )
                else:
                    s_grp = d_grp
                # Multi-dimensional (`r_g >= 2`) subspace quadratic Wald statistic `Q_S = beta_S^T Sigma_S^+ beta_S`
                if grp_id_ok and len(c_slice) >= 2:
                    r_sz = len(c_slice)
                    b_sub = [beta_basis_all[ck] for ck in c_slice]
                    cov_sub = [
                        [
                            (
                                math.fsum(
                                    g0_tilde_pinv[ck_r][ka]
                                    * math.fsum(om_tilde[ka][kb] * g0_tilde_pinv[ck_c][kb] for kb in range(n_basis))
                                    for ka in range(n_basis)
                                )
                                if om_tilde is not None
                                else (g0_tilde_pinv[ck_r][ck_c] * post_reg_var_ratio)
                            )
                            for ck_c in c_slice
                        ]
                        for ck_r in c_slice
                    ]
                    ev_cs, vc_cs = _ec.eigh_symmetric_dense(cov_sub)
                    max_ev_cs = max(ev_cs, default=0.0)
                    q_wald = 0.0
                    eff_df_w = 0
                    for m_w, lam_w in enumerate(ev_cs):
                        if lam_w > 1e-8 * max(1e-12, max_ev_cs):
                            eff_df_w += 1
                            proj_w = math.fsum(vc_cs[a_w][m_w] * b_sub[a_w] for a_w in range(r_sz))
                            q_wald += (proj_w * proj_w) / lam_w
                    eq_group_wald_q_by_grp[g_a] = q_wald
                    eq_group_wald_df_by_grp[g_a] = eff_df_w
                    eq_group_wald_abs_z_by_grp[g_a] = _ec.chi2_to_equiv_abs_z(q_wald, max(1, eff_df_w))
                eq_group_beta_by_grp.append(b_grp)
                eq_group_dcov_by_grp.append(d_grp)
                eq_group_scov_by_grp.append(s_grp)
                eta_grp = (1.0 / max(1.0, c0_tilde_pinv[c0][c0])) if grp_id_ok else 0.0
                indiv_ok = bool(grp_id_ok and len(m_list) == 1)
                for idx_m in m_list:
                    nullspace_dependent_by_idx[idx_m] = bool(not grp_id_ok)
                    individual_identifiable_by_idx[idx_m] = indiv_ok
                    residual_info_frac_by_idx[idx_m] = eta_grp if indiv_ok else 0.0
                    if indiv_ok and b_grp is not None:
                        joint_beta_by_idx[idx_m] = b_grp
                        joint_diag_cov_by_idx[idx_m] = d_grp
                        joint_sand_cov_by_idx[idx_m] = s_grp
                    else:
                        joint_beta_by_idx[idx_m] = None
                        joint_diag_cov_by_idx[idx_m] = d_grp
                        joint_sand_cov_by_idx[idx_m] = s_grp

            # Equivariant conditional multi-family permutation Z-scores (`perm_cond_z` -> `conditional_perm_q_value`)
            # evaluated in the EXACT same `[1, cov_e]` Frisch-Waugh-Lovell space via pivotal WLS BLAS (`S-04`, `E-04`, `P2-01`)!
            if exchangeable_allocations_allowed and perm_neg_y_vecs and len(deconv_genes) == n_g:
                obs_sig_tot = math.sqrt(max(1e-6, sigma_bio_sq_obs + med_obs_se_sq))
                obs_perm_grp_z, perm_grp_z_mat = _ec.eval_fwl_consistent_permutation_z_matrix(
                    neg_y_dg,
                    perm_neg_y_vecs,
                    w_dg,
                    e_cent_dg,
                    s_ee_w,
                    has_cov_e_deconv,
                    col_sparse,
                    grp_proj_weights,
                    g0_tilde_pinv,
                    eq_group_dcov_by_grp,
                    eq_group_identifiable_by_grp,
                    obs_sig_tot,
                    group_col_slices=group_col_slices,
                    g0_tilde_rank=pre_reg_rank,
                    use_numpy=_ec.HAS_NUMPY,
                )
                n_dist_cond = len(perm_grp_z_mat) + 1
                for group, identifiable in enumerate(eq_group_identifiable_by_grp):
                    if not identifiable:
                        continue
                    observed = obs_perm_grp_z[group]
                    gain = sum(row[group] >= observed - 1e-9 for row in perm_grp_z_mat)
                    loss = sum(row[group] <= observed + 1e-9 for row in perm_grp_z_mat)
                    group_permutation_p[group, "gain"] = (gain + 1) / n_dist_cond
                    group_permutation_p[group, "loss"] = (loss + 1) / n_dist_cond
                for i_f, identifiable in enumerate(individual_identifiable_by_idx):
                    if identifiable:
                        group = eq_group_idx_by_fam_idx[i_f]
                        perm_cond_p_gain_by_idx[i_f] = group_permutation_p.get((group, "gain"))
                        perm_cond_p_loss_by_idx[i_f] = group_permutation_p.get((group, "loss"))

        def _bh_adjust(p_triples: list[tuple[float, int, str]]) -> dict[tuple[int, str], float]:
            out_q: dict[tuple[int, str], float] = {}
            if not p_triples:
                return out_q
            tot_h = max(1, len(p_triples))
            s_triples = sorted(p_triples, key=lambda item: item[0])
            r_min = 1.0
            for r_rev in range(len(s_triples) - 1, -1, -1):
                pv, ci, sd = s_triples[r_rev]
                bh_v = min(1.0, pv * tot_h / float(r_rev + 1))
                r_min = min(r_min, bh_v)
                out_q[(ci, sd)] = r_min
            return out_q

        enrich_dir_pvals: list[tuple[float, int, str]] = []
        all_target_shift_pvals: list[tuple[float, int, str]] = []
        dir_pvals: list[tuple[float, int, str]] = []
        cond_dir_pvals: list[tuple[float, int, str]] = []
        grp_cond_dir_pvals: list[tuple[float, int, str]] = []
        perm_dir_pvals: list[tuple[float, int, str]] = []
        cond_perm_dir_pvals: list[tuple[float, int, str]] = []
        cam_ref_pvals: list[tuple[float, int, str]] = []
        rho_dir_pvals: dict[float, list[tuple[float, int, str]]] = {rv: [] for rv in rho_grid}
        admissible_hyp_count = 0

        # Precompute collapsed equivalence-group Z and p-values (1 hypothesis per distinct group & direction!)
        grp_z_gain_by_grp: list[float | None] = [None] * len(eq_groups_members_idx)
        grp_z_loss_by_grp: list[float | None] = [None] * len(eq_groups_members_idx)
        grp_p_gain_by_grp: list[float | None] = [None] * len(eq_groups_members_idx)
        grp_p_loss_by_grp: list[float | None] = [None] * len(eq_groups_members_idx)
        for g_a, m_list in enumerate(eq_groups_members_idx):
            if g_a >= len(eq_group_beta_by_grp) or not eq_group_identifiable_by_grp[g_a]:
                continue
            b_grp_v = eq_group_beta_by_grp[g_a]
            if b_grp_v is None:
                continue
            dc_g = eq_group_dcov_by_grp[g_a]
            sc_g = eq_group_scov_by_grp[g_a]
            max_vu_g = max((float(raw_cands[im].get("camera_vif_up", 1.0)) for im in m_list), default=1.0)
            max_vd_g = max((float(raw_cands[im].get("camera_vif_dn", 1.0)) for im in m_list), default=1.0)
            vif_ug = (1.0 - sand_alpha_cor) * max_vu_g + sand_alpha_cor
            vif_dg = (1.0 - sand_alpha_cor) * max_vd_g + sand_alpha_cor
            se_g_up = math.sqrt(max(1e-12, sc_g, vif_ug * dc_g))
            se_g_dn = math.sqrt(max(1e-12, sc_g, vif_dg * dc_g))
            gz_g = float(b_grp_v) / se_g_up
            gz_l = (-float(b_grp_v)) / se_g_dn
            grp_has_loss = any(
                (float(raw_cands[im]["fam_share"]) > 0.0)
                or (is_partial_baseline_panel and str(raw_cands[im]["baseline_mirna_status"]) == "unmeasured_in_baseline_panel")
                for im in m_list
            )
            wald_df_g = eq_group_wald_df_by_grp[g_a] if g_a < len(eq_group_wald_df_by_grp) else 0
            wald_q_g = eq_group_wald_q_by_grp[g_a] if g_a < len(eq_group_wald_q_by_grp) else 0.0
            if wald_df_g >= 2 and len(m_list) >= 2:
                # S-01 (v1.23.2): Exact level-alpha subspace Wald calibration (ZERO `max(gz, wald)` double-dipping and ZERO 2x one-sided inflation!):
                # - Bidirectional opposite-sign subspace (`has_gain_shift and has_loss_shift`, e.g. `beta_1 = -0.85, beta_2 = +0.85`):
                #   apply exact 2-direction Bonferroni (`2 * P(chi^2_{df} >= Q / vif_scale)`) mapped through one-sided `Phi^{-1}(1 - p)`.
                # - Unidirectional / null regime: use spherically symmetric `sgn(b_grp_v) * chi2_to_equiv_abs_z(Q / vif_scale, df)`,
                #   which is EXACTLY `N(0, 1)` under H_0 with opposite signs on `gain` vs `loss`!
                vif_scale_up = max(1.0, (vif_ug * dc_g) / max(1e-12, sc_g))
                vif_scale_dn = max(1.0, (vif_dg * dc_g) / max(1e-12, sc_g))
                has_gain_shift = any(
                    float(raw_cands[im].get("pop_mean_shift_gain", raw_cands[im]["mean_shift_gain"])) <= -0.08 for im in m_list
                )
                has_loss_shift = grp_has_loss and any(
                    float(raw_cands[im].get("pop_mean_shift_loss", raw_cands[im]["mean_shift_loss"])) >= 0.08 for im in m_list
                )
                if has_gain_shift and has_loss_shift:
                    lp_bonf_up = min(0.0, _ec.log_chi2_upper_tail_p(wald_q_g / vif_scale_up, wald_df_g) + math.log(2.0))
                    lp_bonf_dn = min(0.0, _ec.log_chi2_upper_tail_p(wald_q_g / vif_scale_dn, wald_df_g) + math.log(2.0))
                    gz_g = _ec.norm_isf_one_sided_from_log_p(lp_bonf_up)
                    gz_l = _ec.norm_isf_one_sided_from_log_p(lp_bonf_dn)
                else:
                    zw_up = _ec.chi2_to_equiv_abs_z(wald_q_g / vif_scale_up, wald_df_g)
                    zw_dn = _ec.chi2_to_equiv_abs_z(wald_q_g / vif_scale_dn, wald_df_g)
                    sgn_b = 1.0 if float(b_grp_v) >= 0.0 else -1.0
                    gz_g = sgn_b * zw_up
                    gz_l = -sgn_b * zw_dn
            grp_z_gain_by_grp[g_a] = gz_g
            grp_z_loss_by_grp[g_a] = gz_l
            grp_pop_ok = estimable_treatment_contrast and any(bool(raw_cands[im]["fam_pop_estimable"]) for im in m_list)
            if grp_pop_ok:
                gpg = _pop_upper_tail_p(gz_g / pop_ns_gain)
                gpl = _pop_upper_tail_p(gz_l / pop_ns_loss)
                grp_p_gain_by_grp[g_a] = gpg
                grp_p_loss_by_grp[g_a] = gpl
                grp_cond_dir_pvals.append((gpg, g_a, "gain"))
                if grp_has_loss:
                    grp_cond_dir_pvals.append((gpl, g_a, "loss"))

        for idx, c in enumerate(raw_cands):
            has_base_loss = (float(c["fam_share"]) > 0.0) or (
                is_partial_baseline_panel and str(c["baseline_mirna_status"]) == "unmeasured_in_baseline_panel"
            )
            c["has_base_loss"] = has_base_loss
            indiv_id_ok = bool(individual_identifiable_by_idx[idx])
            g_a_idx = eq_group_idx_by_fam_idx[idx]
            c["individual_identifiable"] = indiv_id_ok
            c["nullspace_dependent"] = bool(nullspace_dependent_by_idx[idx])
            c["eq_group_id"] = eq_group_id_by_idx[idx]
            c["eq_group_members"] = eq_group_members_by_idx[idx]
            c["eq_group_idx"] = g_a_idx
            c["eq_group_beta_gain"] = eq_group_beta_by_grp[g_a_idx] if g_a_idx < len(eq_group_beta_by_grp) else None
            c["eq_group_beta_loss"] = (
                (-float(eq_group_beta_by_grp[g_a_idx]))
                if (g_a_idx < len(eq_group_beta_by_grp) and eq_group_beta_by_grp[g_a_idx] is not None)
                else None
            )
            c["eq_group_z_gain"] = grp_z_gain_by_grp[g_a_idx] if g_a_idx < len(grp_z_gain_by_grp) else None
            c["eq_group_z_loss"] = grp_z_loss_by_grp[g_a_idx] if g_a_idx < len(grp_z_loss_by_grp) else None
            c["eq_group_p_gain"] = grp_p_gain_by_grp[g_a_idx] if g_a_idx < len(grp_p_gain_by_grp) else None
            c["eq_group_p_loss"] = grp_p_loss_by_grp[g_a_idx] if g_a_idx < len(grp_p_loss_by_grp) else None
            c["unique_observed_target_count"] = int(unique_obs_targets_by_idx[idx])
            c["unique_observed_target_weight_share"] = float(unique_obs_weight_share_by_idx[idx])
            c["residual_information_fraction"] = float(residual_info_frac_by_idx[idx])
            c["cond_perm_p_gain"] = perm_cond_p_gain_by_idx[idx] if indiv_id_ok else None
            c["cond_perm_p_loss"] = perm_cond_p_loss_by_idx[idx] if indiv_id_ok else None
            admissible_hyp_count += 2 if has_base_loss else 1
            ez_g = (float(c["enrich_z_gain_raw"]) - med_gain) / ns_gain
            ez_l = (float(c["enrich_z_loss_raw"]) - med_loss) / ns_loss
            c["enrich_z_gain_cal"] = ez_g
            c["enrich_z_loss_cal"] = ez_l
            ep_g = 0.5 * math.erfc(ez_g / math.sqrt(2.0))
            ep_l = 0.5 * math.erfc(ez_l / math.sqrt(2.0))
            c["enrich_p_gain"] = ep_g
            c["enrich_p_loss"] = ep_l
            enrich_dir_pvals.append((ep_g, idx, "gain"))
            enrich_dir_pvals.append((ep_l, idx, "loss"))

            j_beta = joint_beta_by_idx[idx]
            j_dcov = joint_diag_cov_by_idx[idx]
            j_scov = joint_sand_cov_by_idx[idx]
            vif_u_eff = (1.0 - sand_alpha_cor) * float(c.get("camera_vif_up", 1.0)) + sand_alpha_cor
            vif_d_eff = (1.0 - sand_alpha_cor) * float(c.get("camera_vif_dn", 1.0)) + sand_alpha_cor
            se_j_up = math.sqrt(max(1e-12, j_scov, vif_u_eff * j_dcov))
            se_j_dn = math.sqrt(max(1e-12, j_scov, vif_d_eff * j_dcov))
            if indiv_id_ok and j_beta is not None:
                jz_g: float | None = float(j_beta) / se_j_up
                jz_l: float | None = (-float(j_beta)) / se_j_dn
                c["joint_beta_gain"] = float(j_beta)
                c["joint_beta_loss"] = -float(j_beta)
                c["joint_z_gain"] = jz_g
                c["joint_z_loss"] = jz_l
            else:
                jz_g = None
                jz_l = None
                c["joint_beta_gain"] = None
                c["joint_beta_loss"] = None
                c["joint_z_gain"] = None
                c["joint_z_loss"] = None
            c["max_target_overlap_jaccard"] = max_jaccard_by_idx[idx]
            c["most_overlapping_family"] = most_overlap_fam_by_idx[idx]

            if estimable_treatment_contrast and bool(c["fam_pop_estimable"]):
                zg = float(c["z_pop_gain_raw"]) / pop_ns_gain
                zl = float(c["z_pop_loss_raw"]) / pop_ns_loss
                c["z_gain_cal"] = zg
                c["z_loss_cal"] = zl
                pg = _pop_upper_tail_p(zg)
                pl = _pop_upper_tail_p(zl)
                c["p_gain"] = pg
                c["p_loss"] = pl
                all_target_shift_pvals.append((pg, idx, "gain"))
                all_target_shift_pvals.append((pl, idx, "loss"))
                dir_pvals.append((pg, idx, "gain"))
                if has_base_loss:
                    dir_pvals.append((pl, idx, "loss"))
                if indiv_id_ok and jz_g is not None and jz_l is not None:
                    cpg = _pop_upper_tail_p(jz_g / pop_ns_gain)
                    cpl = _pop_upper_tail_p(jz_l / pop_ns_loss)
                    c["cond_p_gain"] = cpg
                    c["cond_p_loss"] = cpl
                    cond_dir_pvals.append((cpg, idx, "gain"))
                    if has_base_loss:
                        cond_dir_pvals.append((cpl, idx, "loss"))
                else:
                    c["cond_p_gain"] = None
                    c["cond_p_loss"] = None
                if c.get("perm_p_gain") is not None and c.get("perm_p_loss") is not None:
                    perm_dir_pvals.append((float(c["perm_p_gain"]), idx, "gain"))
                    if has_base_loss:
                        perm_dir_pvals.append((float(c["perm_p_loss"]), idx, "loss"))
                if indiv_id_ok and c.get("cond_perm_p_gain") is not None and c.get("cond_perm_p_loss") is not None:
                    cond_perm_dir_pvals.append((float(c["cond_perm_p_gain"]), idx, "gain"))
                    if has_base_loss:
                        cond_perm_dir_pvals.append((float(c["cond_perm_p_loss"]), idx, "loss"))
                if c.get("cam_ref_p_gain") is not None and c.get("cam_ref_p_loss") is not None:
                    cam_ref_pvals.append((float(c["cam_ref_p_gain"]), idx, "gain"))
                    if has_base_loss:
                        cam_ref_pvals.append((float(c["cam_ref_p_loss"]), idx, "loss"))
                if is_summary_se_mode and c["rho_z_by_val"]:
                    for rv in rho_grid:
                        rz_g, rz_l = c["rho_z_by_val"][rv]
                        rho_dir_pvals[rv].append((0.5 * math.erfc((rz_g / pop_ns_gain) / math.sqrt(2.0)), idx, "gain"))
                        if has_base_loss:
                            rho_dir_pvals[rv].append((0.5 * math.erfc((rz_l / pop_ns_loss) / math.sqrt(2.0)), idx, "loss"))
            else:
                c["z_gain_cal"] = ez_g
                c["z_loss_cal"] = ez_l
                c["p_gain"] = None
                c["p_loss"] = None
                c["cond_p_gain"] = None
                c["cond_p_loss"] = None
                if c.get("cam_ref_p_gain") is not None and c.get("cam_ref_p_loss") is not None:
                    cam_ref_pvals.append((float(c["cam_ref_p_gain"]), idx, "gain"))
                    if has_base_loss:
                        cam_ref_pvals.append((float(c["cam_ref_p_loss"]), idx, "loss"))

        enrich_q_map = _bh_adjust(enrich_dir_pvals)
        target_shift_q_map = _bh_adjust(all_target_shift_pvals) if (estimable_treatment_contrast and all_target_shift_pvals) else {}
        q_map = _bh_adjust(dir_pvals) if (estimable_treatment_contrast and dir_pvals) else {}
        cond_q_map = _bh_adjust(cond_dir_pvals) if (estimable_treatment_contrast and cond_dir_pvals) else {}
        grp_cond_q_map = _bh_adjust(grp_cond_dir_pvals) if (estimable_treatment_contrast and grp_cond_dir_pvals) else {}
        group_permutation_q = _bh_adjust([
            (group_permutation_p[group, side], group, side)
            for _, group, side in grp_cond_dir_pvals
            if (group, side) in group_permutation_p
        ])
        perm_q_map = _bh_adjust(perm_dir_pvals) if (estimable_treatment_contrast and perm_dir_pvals) else {}
        cond_perm_q_map = _bh_adjust(cond_perm_dir_pvals) if (estimable_treatment_contrast and cond_perm_dir_pvals) else {}
        cam_ref_q_map = _bh_adjust(cam_ref_pvals) if has_camera_ref else {}
        rho_q_maps = {rv: _bh_adjust(rho_dir_pvals[rv]) for rv in rho_grid} if is_summary_se_mode else {}

        # Detect collinearity shadow families (`Jaccard/containment >= 0.30` with a stronger identifiable family or equivalence group in the same direction)
        shadow_of_by_idx_side: dict[tuple[int, str], str] = {}
        for idx_s in range(n_fams_eval):
            if not high_overlap_neighbors[idx_s] or not bool(raw_cands[idx_s]["individual_identifiable"]):
                continue
            for sd_s in ("gain", "loss"):
                jz_self_opt = raw_cands[idx_s]["joint_z_gain" if sd_s == "gain" else "joint_z_loss"]
                if jz_self_opt is None:
                    continue
                jz_self = float(jz_self_opt)
                cq_self = cond_q_map.get((idx_s, sd_s))
                marg_q_self = q_map.get((idx_s, sd_s)) if estimable_treatment_contrast else enrich_q_map.get((idx_s, sd_s))
                if marg_q_self is None or float(marg_q_self) >= 0.05:
                    continue
                if cq_self is not None and float(cq_self) < 0.05 and jz_self >= 2.0:
                    continue
                if cq_self is None and jz_self >= 1.96:
                    continue
                best_dom: tuple[float, str] | None = None
                for nbr_idx, _jac in high_overlap_neighbors[idx_s]:
                    nbr_c = raw_cands[nbr_idx]
                    jz_nbr_opt = nbr_c["joint_z_gain" if sd_s == "gain" else "joint_z_loss"]
                    if jz_nbr_opt is not None:
                        jz_nbr = float(jz_nbr_opt)
                        cq_nbr = cond_q_map.get((nbr_idx, sd_s))
                        nbr_lbl = str(nbr_c["fam"])
                    else:
                        gz_nbr_opt = nbr_c["eq_group_z_gain" if sd_s == "gain" else "eq_group_z_loss"]
                        if gz_nbr_opt is None:
                            continue
                        jz_nbr = float(gz_nbr_opt)
                        cq_nbr = grp_cond_q_map.get((int(nbr_c["eq_group_idx"]), sd_s))
                        nbr_lbl = str(nbr_c["eq_group_id"] or nbr_c["fam"])
                    nbr_ok = (cq_nbr is not None and float(cq_nbr) < 0.05 and jz_nbr >= 2.0) if estimable_treatment_contrast else (jz_nbr >= 2.5)
                    if nbr_ok and jz_nbr > jz_self + 0.75:
                        cand_dom = (jz_nbr, nbr_lbl)
                        if best_dom is None or cand_dom[0] > best_dom[0]:
                            best_dom = cand_dom
                if best_dom is not None:
                    shadow_of_by_idx_side[(idx_s, sd_s)] = best_dom[1]

        dist_eval_count = int(permutation_design_summary.get("distinctAllocationsEvaluated") or 1)
        tot_exchangeable_count = int(permutation_design_summary.get("totalDistinctExchangeableAllocations") or 1)
        tot_hyp_scope = max(1, admissible_hyp_count if admissible_hyp_count > 0 else 2 * len(raw_cands))
        has_perm_eval = bool(exchangeable_allocations_allowed and dist_eval_count >= 2)
        min_ach_perm_p = permutation_design_summary.get("minAchievablePermutationP")
        min_single_driver_q = (
            round(min(1.0, float(tot_hyp_scope) / float(dist_eval_count)), 6) if has_perm_eval else None
        )
        single_hyp_p005_ok = bool(
            estimable_treatment_contrast and has_perm_eval and (1.0 / float(dist_eval_count)) <= (0.05 + 1e-12)
        )
        single_driver_fdr_achievable = bool(
            estimable_treatment_contrast
            and has_perm_eval
            and (float(tot_hyp_scope) / float(dist_eval_count)) < 0.05
        )
        fdr_perm_sufficient = bool(
            single_driver_fdr_achievable or any(pq < 0.05 for pq in perm_q_map.values())
        )

        def _build_directional_row(idx_c: int, c: dict[str, Any], side: str) -> tuple[dict[str, Any], bool, bool]:
            fam_str = str(c["fam"])
            fam_share_val = float(c["fam_share"])
            baseline_loss_supported = bool(c.get("has_base_loss", fam_share_val > 0.0))
            fam_pop_ok = bool(estimable_treatment_contrast and c["fam_pop_estimable"])
            indiv_id_ok = bool(c.get("individual_identifiable", True))
            null_dep_row = bool(c.get("nullspace_dependent", False))
            eq_grp_id = str(c.get("eq_group_id") or "")
            eq_grp_members = list(c.get("eq_group_members") or [fam_str])
            eq_grp_idx = int(c.get("eq_group_idx", idx_c))
            group_perm_key = (eq_grp_idx, side)
            group_p_perm = group_permutation_p.get(group_perm_key) if group_perm_key in group_permutation_q else None
            group_q_perm = group_permutation_q.get(group_perm_key)
            uniq_obs_cnt = int(c.get("unique_observed_target_count", 0))
            uniq_obs_w_sh = float(c.get("unique_observed_target_weight_share", 1.0))
            resid_info_frac = float(c.get("residual_information_fraction", 1.0))
            target_shifts = c["target_shifts"]
            se_obs_target_shifts = c["se_obs_target_shifts"]
            shadow_of_fam = shadow_of_by_idx_side.get((idx_c, side), "")
            is_shadow_row = bool(shadow_of_fam)
            opp_sd = "loss" if side == "gain" else "gain"
            opp_g_key = "eq_group_z_loss" if side == "gain" else "eq_group_z_gain"
            has_strong_opp_driver = any(
                (raw_cands[k_o][opp_g_key] is not None)
                and float(raw_cands[k_o][opp_g_key]) >= 3.5
                and grp_cond_q_map.get((int(raw_cands[k_o]["eq_group_idx"]), opp_sd), 1.0) < 0.05
                for k_o in range(n_fams_eval)
            )
            if side == "gain":
                enrich_z = float(c["enrich_z_gain_cal"])
                static_wcs_z = float(c["static_wcs_z_gain"])
                enrich_p = float(c["enrich_p_gain"])
                enrich_q = float(enrich_q_map.get((idx_c, "gain"), 1.0))
                side_z = float(c["z_gain_cal"]) if fam_pop_ok else enrich_z
                side_raw_z = float(c["z_pop_gain_raw"]) if fam_pop_ok else float(c["enrich_z_gain_raw"])
                pop_z_opt = round(float(c["z_gain_cal"]), 4) if fam_pop_ok else None
                side_p = c.get("p_gain") if fam_pop_ok else None
                tshift_q = target_shift_q_map.get((idx_c, "gain")) if fam_pop_ok else None
                side_q = q_map.get((idx_c, "gain")) if fam_pop_ok else None
                j_beta_val: float | None = float(c["joint_beta_gain"]) if (indiv_id_ok and c["joint_beta_gain"] is not None) else None
                j_z_val: float | None = float(c["joint_z_gain"]) if (indiv_id_ok and c["joint_z_gain"] is not None) else None
                eq_beta_val: float | None = float(c["eq_group_beta_gain"]) if c["eq_group_beta_gain"] is not None else None
                eq_z_val: float | None = float(c["eq_group_z_gain"]) if c["eq_group_z_gain"] is not None else None
                eq_p_val = c.get("eq_group_p_gain") if fam_pop_ok else None
                eq_q_val = grp_cond_q_map.get((eq_grp_idx, "gain")) if fam_pop_ok else None
                cond_p = c.get("cond_p_gain") if (fam_pop_ok and indiv_id_ok) else None
                cond_q = cond_q_map.get((idx_c, "gain")) if (fam_pop_ok and indiv_id_ok) else None
                cond_perm_p = c.get("cond_perm_p_gain") if (fam_pop_ok and indiv_id_ok) else None
                cond_perm_q = cond_perm_q_map.get((idx_c, "gain")) if (fam_pop_ok and indiv_id_ok) else None
                side_perm_p = (
                    c.get("perm_p_gain")
                    if (fam_pop_ok or population_inference_status == "pseudoreplicated_single_unit_per_group")
                    else None
                )
                side_perm_q = perm_q_map.get((idx_c, "gain")) if fam_pop_ok else None
                side_vif = float(c.get("camera_vif_up", 1.0))
                cam_t = c.get("cam_ref_t_gain")
                cam_p = c.get("cam_ref_p_gain")
                cam_q = cam_ref_q_map.get((idx_c, "gain")) if has_camera_ref else None
                q_r0 = rho_q_maps[0.0].get((idx_c, "gain")) if (is_summary_se_mode and fam_pop_ok) else None
                q_r001 = rho_q_maps[0.01].get((idx_c, "gain")) if (is_summary_se_mode and fam_pop_ok) else None
                q_r005 = rho_q_maps[0.05].get((idx_c, "gain")) if (is_summary_se_mode and fam_pop_ok) else None
                d_shifts_map: dict[str, float] = c["donor_shifts_gain"]
                lodo_map_side: dict[str, float] = c["lodo_shifts_gain"]
                re_shift_opt: float | None = c["re_shift_gain"]
                all_mean_target_lfc = float(c["mean_shift_gain"])
                pop_mean_target_lfc = float(c["pop_mean_shift_gain"])
                mean_target_lfc = pop_mean_target_lfc if fam_pop_ok else all_mean_target_lfc
                target_shift_dir = "targets_downregulated"
                inferred_dir = "upregulated_driver"
                hypothesis_support = (
                    "gain_of_function_supported_endogenous"
                    if fam_share_val > 0.0
                    else "gain_of_function_supported_de_novo"
                )
                inferred_label = "機能亢進・上昇候補ファミリー (標的群が協調低下)"
                all_concordant_count = sum(1 for t in target_shifts if t[1] < -0.05)
                pop_concordant_count = int(c["se_obs_concordant_gain"])
                within_eff_ok = bool(all_mean_target_lfc <= -0.08 and all_concordant_count >= 3)
                pop_eff_ok = bool(pop_mean_target_lfc <= -0.08 and pop_concordant_count >= 3)
                active_shifts_for_explained = se_obs_target_shifts if fam_pop_ok else target_shifts
                explained = sorted(
                    [t for t in active_shifts_for_explained if t[1] < -0.20],
                    key=lambda x: (x[1] * x[2]),
                )
            else:
                enrich_z = float(c["enrich_z_loss_cal"])
                static_wcs_z = float(c["static_wcs_z_loss"])
                enrich_p = float(c["enrich_p_loss"])
                enrich_q = float(enrich_q_map.get((idx_c, "loss"), 1.0))
                side_z = float(c["z_loss_cal"]) if fam_pop_ok else enrich_z
                side_raw_z = float(c["z_pop_loss_raw"]) if fam_pop_ok else float(c["enrich_z_loss_raw"])
                pop_z_opt = round(float(c["z_loss_cal"]), 4) if fam_pop_ok else None
                side_p = c.get("p_loss") if fam_pop_ok else None
                tshift_q = target_shift_q_map.get((idx_c, "loss")) if fam_pop_ok else None
                side_q = q_map.get((idx_c, "loss")) if (fam_pop_ok and baseline_loss_supported) else None
                j_beta_val = float(c["joint_beta_loss"]) if (indiv_id_ok and c["joint_beta_loss"] is not None) else None
                j_z_val = float(c["joint_z_loss"]) if (indiv_id_ok and c["joint_z_loss"] is not None) else None
                eq_beta_val = float(c["eq_group_beta_loss"]) if c["eq_group_beta_loss"] is not None else None
                eq_z_val = float(c["eq_group_z_loss"]) if c["eq_group_z_loss"] is not None else None
                eq_p_val = c.get("eq_group_p_loss") if (fam_pop_ok and baseline_loss_supported) else None
                eq_q_val = grp_cond_q_map.get((eq_grp_idx, "loss")) if (fam_pop_ok and baseline_loss_supported) else None
                cond_p = c.get("cond_p_loss") if (fam_pop_ok and baseline_loss_supported and indiv_id_ok) else None
                cond_q = cond_q_map.get((idx_c, "loss")) if (fam_pop_ok and baseline_loss_supported and indiv_id_ok) else None
                cond_perm_p = c.get("cond_perm_p_loss") if (fam_pop_ok and baseline_loss_supported and indiv_id_ok) else None
                cond_perm_q = cond_perm_q_map.get((idx_c, "loss")) if (fam_pop_ok and baseline_loss_supported and indiv_id_ok) else None
                side_perm_p = (
                    c.get("perm_p_loss")
                    if (fam_pop_ok or population_inference_status == "pseudoreplicated_single_unit_per_group")
                    else None
                )
                side_perm_q = perm_q_map.get((idx_c, "loss")) if (fam_pop_ok and baseline_loss_supported) else None
                side_vif = float(c.get("camera_vif_dn", 1.0))
                cam_t = c.get("cam_ref_t_loss")
                cam_p = c.get("cam_ref_p_loss")
                cam_q = cam_ref_q_map.get((idx_c, "loss")) if (has_camera_ref and baseline_loss_supported) else None
                q_r0 = rho_q_maps[0.0].get((idx_c, "loss")) if (is_summary_se_mode and fam_pop_ok and baseline_loss_supported) else None
                q_r001 = rho_q_maps[0.01].get((idx_c, "loss")) if (is_summary_se_mode and fam_pop_ok and baseline_loss_supported) else None
                q_r005 = rho_q_maps[0.05].get((idx_c, "loss")) if (is_summary_se_mode and fam_pop_ok and baseline_loss_supported) else None
                d_shifts_map = c["donor_shifts_loss"]
                lodo_map_side = c["lodo_shifts_loss"]
                re_shift_opt = c["re_shift_loss"]
                all_mean_target_lfc = float(c["mean_shift_loss"])
                pop_mean_target_lfc = float(c["pop_mean_shift_loss"])
                mean_target_lfc = pop_mean_target_lfc if fam_pop_ok else all_mean_target_lfc
                target_shift_dir = "targets_upregulated"
                all_concordant_count = sum(1 for t in target_shifts if t[1] > 0.05)
                pop_concordant_count = int(c["se_obs_concordant_loss"])
                within_eff_ok = bool(all_mean_target_lfc >= 0.08 and all_concordant_count >= 3)
                pop_eff_ok = bool(pop_mean_target_lfc >= 0.08 and pop_concordant_count >= 3)
                if baseline_loss_supported:
                    inferred_dir = "downregulated_driver"
                    if fam_share_val > 0.0:
                        hypothesis_support = "loss_of_function_supported_by_baseline"
                        inferred_label = "機能喪失・低下候補ファミリー (基準時発現あり＋標的群が脱抑制上昇)"
                    else:
                        hypothesis_support = "loss_of_function_unmeasured_partial_panel"
                        inferred_label = "機能喪失・低下候補ファミリー (部分パネル未測定＋標的群が脱抑制上昇)"
                else:
                    inferred_dir = "target_upregulation_without_baseline_mirna"
                    hypothesis_support = "target_upregulation_without_baseline_mirna"
                    inferred_label = "標的群上昇のみ (基準時ファミリー発現0%のため機能喪失仮説は非支持)"
                active_shifts_for_explained = se_obs_target_shifts if fam_pop_ok else target_shifts
                explained = sorted(
                    [t for t in active_shifts_for_explained if t[1] > 0.20],
                    key=lambda x: -(x[1] * x[2]),
                )

            # Active-estimator Leave-One-Donor-Out (LODO) sign-flip diagnostic across paired donors
            lodo_sign_flip = False
            influential_donors: list[str] = []
            per_donor_str = ""
            if d_shifts_map:
                per_donor_str = "; ".join(f"{uk}:{d_shifts_map[uk]:+.4f}" for uk in paired_donor_order if uk in d_shifts_map)
                active_ref_shift = (
                    float(re_shift_opt)
                    if (resolved_donor_aggregation == "random_effects_dl" and re_shift_opt is not None)
                    else mean_target_lfc
                )
                if len(paired_donor_order) >= 3 and abs(active_ref_shift) > 1e-4:
                    if lodo_map_side:
                        for uk in paired_donor_order:
                            if uk not in lodo_map_side:
                                continue
                            lodo_val = float(lodo_map_side[uk])
                            if (active_ref_shift > 1e-4 and lodo_val <= 1e-5) or (active_ref_shift < -1e-4 and lodo_val >= -1e-5):
                                lodo_sign_flip = True
                                influential_donors.append(uk)
                    else:
                        d_vals_all = [d_shifts_map[uk] for uk in paired_donor_order]
                        d_tot = math.fsum(d_vals_all)
                        denom_lodo = float(len(paired_donor_order) - 1)
                        for i_d, uk in enumerate(paired_donor_order):
                            lodo_mean = (d_tot - d_vals_all[i_d]) / denom_lodo
                            if (active_ref_shift > 1e-4 and lodo_mean <= 1e-5) or (active_ref_shift < -1e-4 and lodo_mean >= -1e-5):
                                lodo_sign_flip = True
                                influential_donors.append(uk)

            # Within-profile target enrichment status (separated from population significance; signed directional check!)
            within_shift_notable = bool(enrich_q < 0.05 and enrich_z >= 2.5 and within_eff_ok)
            within_enrichment_gated = False
            if target_shift_dir == "targets_upregulated" and not baseline_loss_supported:
                within_enrichment_notable = False
                if within_shift_notable:
                    within_enrichment_gated = True
            else:
                within_enrichment_notable = within_shift_notable

            has_competing_overlap_nbr = any(
                q_map.get((nbr_i, side), 1.0) < 0.10
                for nbr_i, _ov_v in high_overlap_neighbors[idx_c]
            ) if fam_pop_ok else False
            needs_unique_cond_id = bool(resid_info_frac < 0.50 or has_competing_overlap_nbr)
            unique_signal_ok = bool(
                indiv_id_ok
                and (
                    (not fam_pop_ok and resid_info_frac >= 0.05)
                    or (cond_q is not None and float(cond_q) < 0.05 and j_z_val is not None and float(j_z_val) >= 2.0)
                )
            )
            is_eq_group_sig = bool(
                len(eq_grp_members) >= 2
                and fam_pop_ok
                and (side == "gain" or baseline_loss_supported)
                and pop_eff_ok
                and eq_q_val is not None
                and float(eq_q_val) < 0.05
                and eq_z_val is not None
                and float(eq_z_val) >= 2.0
                and side_q is not None
                and float(side_q) < 0.05
                and side_z >= 2.5
            )
            if not indiv_id_ok:
                if len(eq_grp_members) >= 2:
                    row_ident_status = (
                        "group_detected_individually_unidentifiable"
                        if is_eq_group_sig
                        else "collinear_equivalence_group_unidentifiable"
                    )
                else:
                    row_ident_status = "rank_deficient_multi_collinear_unidentifiable"
            elif needs_unique_cond_id and fam_pop_ok and not unique_signal_ok:
                row_ident_status = "near_collinear_insufficient_unique_target_signal"
            else:
                row_ident_status = str(c["identifiability"])

            if not fam_pop_ok:
                target_shift_sig = False
                is_sig = False
                was_gated = within_enrichment_gated
                if not estimable_treatment_contrast:
                    if design_identifiability == "unestimable_batch_confounded":
                        evaluability_str = "推定不能（バッチ完全交絡）"
                    elif population_inference_status == "unestimable_without_replicates_or_se":
                        evaluability_str = "プロファイル内標的濃縮順位のみ（反復・SEなしのため集団q=NA）"
                    elif min_ach_perm_p is not None:
                        evaluability_str = f"プロファイル内濃縮順位のみ・集団q=NA（{independent_units_summary}, 最小置換p={min_ach_perm_p}）"
                    else:
                        evaluability_str = f"推定不能（残差自由度不足: {independent_units_summary}）"
                    sig_basis = population_inference_status
                else:
                    evaluability_str = (
                        f"プロファイル内濃縮順位のみ・集団q=NA（SE既知標的 {int(c['se_obs_targets_cnt'])}/{int(c['tlist_len'])}件・"
                        f"重み被覆{float(c['se_obs_weight_share']) * 100.0:.0f}%・背景SE被覆{float(c['bg_se_cov_pct']):.1f}%不足）"
                    )
                    sig_basis = "unestimable_insufficient_observed_se_coverage"
                sig_basis_label = evaluability_str
            else:
                assert tshift_q is not None and side_p is not None
                target_shift_sig = bool(tshift_q < 0.05 and side_z >= 2.5 and pop_eff_ok)
                was_gated = False
                eff_jz_for_opp = float(j_z_val) if j_z_val is not None else (float(eq_z_val) if eq_z_val is not None else 0.0)
                is_opp_spill_ghost = bool(
                    n_fams_eval >= 2
                    and has_strong_opp_driver
                    and eff_jz_for_opp < 1.96
                    and (cond_q is None or float(cond_q) >= 0.10)
                )
                if target_shift_dir == "targets_upregulated" and not baseline_loss_supported:
                    is_sig = False
                    if target_shift_sig:
                        was_gated = True
                elif not indiv_id_ok:
                    is_sig = False
                elif needs_unique_cond_id and not unique_signal_ok:
                    is_sig = False
                else:
                    assert side_q is not None
                    # S-04 (3A): Eliminate the arbitrary `ov >= 0.30` overlap cliff—any candidate evaluated in a
                    # multi-family system (`n_fams_eval >= 2`) MUST retain genuine conditional joint deconvolution
                    # signal (`j_z_val >= 1.96` and `cond_q < 0.05`) so overlap spillover at `ov = 0.28` with `j_z = 0`
                    # is never called `is_significant = True`!
                    joint_cond_consistent = bool(
                        n_fams_eval < 2
                        or (
                            j_z_val is not None
                            and float(j_z_val) >= 1.96
                            and (cond_q is None or float(cond_q) < 0.05)
                        )
                    )
                    is_sig = bool(
                        side_q < 0.05
                        and side_z >= 2.5
                        and pop_eff_ok
                        and not is_shadow_row
                        and not is_opp_spill_ghost
                        and joint_cond_consistent
                    )
                    if (
                        not is_sig
                        and side_q < 0.05
                        and side_z >= 2.5
                        and pop_eff_ok
                        and not is_shadow_row
                        and not is_opp_spill_ghost
                        and not joint_cond_consistent
                    ):
                        row_ident_status = "near_collinear_insufficient_unique_target_signal"

                if is_summary_se_mode:
                    evaluability_str = (
                        f"要約SE伝播q（仮定相関 ρ={assumed_inter_gene_corr}, "
                        f"SE既知標的 {int(c['se_obs_targets_cnt'])}/{int(c['tlist_len'])}件・背景SE被覆{float(c['bg_se_cov_pct']):.1f}%）"
                    )
                elif side_perm_p is None:
                    evaluability_str = "解析的qのみ（反復置換なし）"
                elif single_driver_fdr_achievable or (side_perm_q is not None and float(side_perm_q) < 0.05):
                    evaluability_str = "解析的q＋置換検定可"
                else:
                    evaluability_str = f"置換q算出済・単独最小到達q={min_single_driver_q}（{independent_units_summary}, 最小p={min_ach_perm_p}）"
                if not indiv_id_ok:
                    evaluability_str += f"・個別条件付きq=NA（同値群/ランク欠損: {eq_grp_id or 'multi_collinear'}）"
                if target_shift_dir == "targets_upregulated" and not baseline_loss_supported:
                    evaluability_str += "・基準未発現のため喪失仮説対象外"

                if is_sig:
                    if side_perm_q is not None and float(side_perm_q) < 0.05:
                        sig_basis = "analytic_and_permutation_fdr"
                        sig_basis_label = "★解析的FDR＋置換FDR有意"
                    elif is_summary_se_mode:
                        sig_basis = "summary_se_propagated_fdr"
                        sig_basis_label = f"★要約SE伝播FDR有意 (ρ={assumed_inter_gene_corr})"
                    elif side_perm_p is None:
                        sig_basis = "analytic_fdr_only_no_replicates"
                        sig_basis_label = "★解析的FDR有意（置換なし）"
                    elif not single_driver_fdr_achievable:
                        sig_basis = "analytic_fdr_only_permutation_underpowered"
                        sig_basis_label = f"★解析的FDR有意（置換で単独判定不能: 最小p={min_ach_perm_p}）"
                    else:
                        sig_basis = "analytic_fdr_only_permutation_ns"
                        sig_basis_label = "★解析的FDR有意（置換qは非有意）"
                elif is_eq_group_sig:
                    sig_basis = "equivalence_group_detected_individually_unidentifiable"
                    sig_basis_label = (
                        f"群として検出・個別識別不能（同値群: {eq_grp_id}, "
                        f"群q={float(eq_q_val):.4g}, 個別条件付きq=NA）"
                    )
                elif (not indiv_id_ok) and side_q is not None and side_q < 0.05 and side_z >= 2.5 and pop_eff_ok:
                    sig_basis = "rank_deficient_collinear_individually_unidentifiable"
                    sig_basis_label = "非有意（正則化前ランク欠損により個別識別不能；条件付きq=NA）"
                elif is_shadow_row and side_q is not None and side_q < 0.05 and side_z >= 2.5 and pop_eff_ok:
                    sig_basis = "collinearity_shadow_of_stronger_driver"
                    sig_basis_label = f"非有意（標的重複影ファミリー: {shadow_of_fam} の条件付き効果で説明）"
                elif needs_unique_cond_id and (not unique_signal_ok) and side_q is not None and side_q < 0.05 and side_z >= 2.5 and pop_eff_ok:
                    sig_basis = "insufficient_unique_target_signal_under_overlap"
                    sig_basis_label = (
                        f"非有意（重複ファミリー間で固有観測標的 {uniq_obs_cnt}件のみでは個別効果識別不足；"
                        f"残余情報比={resid_info_frac:.3f}）"
                    )
                elif is_opp_spill_ghost and side_q is not None and side_q < 0.05 and side_z >= 2.5 and pop_eff_ok:
                    sig_basis = "compositional_confounding_explained_by_joint_model"
                    sig_basis_label = "非有意（逆方向強活性ドライバーによる背景・共変量シフトで説明；同時推定Z<1.96）"
                elif was_gated:
                    sig_basis = "gated_baseline_absent_loss"
                    sig_basis_label = "非有意（基準未発現のため機能喪失除外）"
                else:
                    sig_basis = "not_significant"
                    sig_basis_label = "非有意"

            top_genes = [g for g, _, _ in explained[:5]]
            top_tfs = [g for g, _, _ in explained if g in _ec.HUMAN_TF_REGULATORS][:4]
            cam_t_out = round(float(cam_t), 4) if cam_t is not None else None
            cam_p_out = round(float(cam_p), 8) if cam_p is not None else None
            cam_q_out = round(float(cam_q), 6) if cam_q is not None else None
            row_dict = {
                "rank": 0,
                "enrichment_rank": 0,
                "static_wcs_rank": 0,
                "static_wcs_z_score": round(static_wcs_z, 4),
                "estimand_mode": resolved_estimand_mode,
                "population_inference_status": population_inference_status,
                "independent_units_summary": independent_units_summary,
                "residual_degrees_of_freedom": design_residual_df,
                "moderated_t_degrees_of_freedom": pop_t_df,
                "total_exchangeable_allocations": tot_exchangeable_count,
                "hypothesis_direction": "gain_of_function" if side == "gain" else "loss_of_function",
                "seed_family": fam_str,
                "family_member_count": len(c["members"]),
                "identifiability_status": row_ident_status,
                "individual_identifiable": indiv_id_ok,
                "nullspace_dependent": null_dep_row,
                "equivalence_group_id": eq_grp_id or None,
                "equivalence_group_members": "; ".join(eq_grp_members) if len(eq_grp_members) >= 2 else "",
                "equivalence_group_size": len(eq_grp_members),
                "equivalence_group_beta": round(float(eq_beta_val), 6) if (len(eq_grp_members) >= 2 and eq_beta_val is not None) else None,
                "equivalence_group_z_score": round(float(eq_z_val), 4) if (len(eq_grp_members) >= 2 and eq_z_val is not None) else None,
                "equivalence_group_p_value": round(float(eq_p_val), 8) if (len(eq_grp_members) >= 2 and eq_p_val is not None) else None,
                "equivalence_group_q_value": round(float(eq_q_val), 6) if (len(eq_grp_members) >= 2 and eq_q_val is not None) else None,
                "equivalence_group_permutation_p_value": group_p_perm if len(eq_grp_members) >= 2 else None,
                "equivalence_group_permutation_q_value": group_q_perm if len(eq_grp_members) >= 2 else None,
                "equivalence_group_min_permutation_p": min_ach_perm_p if group_p_perm is not None and len(eq_grp_members) >= 2 else None,
                "is_equivalence_group_permutation_supported": bool(len(eq_grp_members) >= 2 and group_q_perm is not None and group_q_perm < 0.05),
                "is_equivalence_group_significant": is_eq_group_sig,
                "is_group_significant": is_eq_group_sig,
                "unique_observed_target_count": uniq_obs_cnt,
                "unique_observed_target_weight_share": round(uniq_obs_w_sh, 6),
                "residual_information_fraction": round(resid_info_frac, 6),
                "unique_signal_identifiable": unique_signal_ok,
                "design_identifiability": design_identifiability,
                "evaluability_status": evaluability_str,
                "significance_basis": sig_basis,
                "significance_basis_label": sig_basis_label,
                "baseline_mirna_status": str(c["baseline_mirna_status"]),
                "baseline_loss_supported": baseline_loss_supported,
                "hypothesis_support": hypothesis_support,
                "expressed_family_members": str(c["expressed_summary"]),
                "candidate_mature_mirnas": str(c["candidate_isoforms_str"]),
                "highest_baseline_member": str(c["rep_mirna"]),
                "representative_miRNA": str(c["rep_mirna"]),
                "target_shift_direction": target_shift_dir,
                "target_shift_q_value": round(float(tshift_q), 6) if tshift_q is not None else None,
                "target_shift_significant": target_shift_sig,
                "inferred_direction": inferred_dir,
                "inferred_label": inferred_label,
                "enrichment_z_score": round(enrich_z, 4),
                "within_profile_enrichment_p_value": round(enrich_p, 8),
                "within_profile_enrichment_q_value": round(enrich_q, 6),
                "within_profile_enrichment_notable": within_enrichment_notable,
                "within_profile_target_shift_notable": within_shift_notable,
                "population_z_score": pop_z_opt,
                "concordance_z_score": round(side_z, 4),
                "raw_z_score": round(side_raw_z, 4),
                "joint_deconv_beta": round(float(j_beta_val), 6) if j_beta_val is not None else None,
                "joint_deconv_z_score": round(float(j_z_val), 4) if j_z_val is not None else None,
                "conditional_p_value": round(float(cond_p), 8) if cond_p is not None else None,
                "conditional_q_value": round(float(cond_q), 6) if cond_q is not None else None,
                "conditional_perm_p_value": round(float(cond_perm_p), 6) if cond_perm_p is not None else None,
                "conditional_perm_q_value": round(float(cond_perm_q), 6) if cond_perm_q is not None else None,
                "max_target_overlap_jaccard": round(float(c["max_target_overlap_jaccard"]), 4),
                "most_overlapping_family": str(c["most_overlapping_family"]),
                "is_collinearity_shadow": is_shadow_row,
                "collinearity_shadow_of": shadow_of_fam,
                "camera_vif": side_vif if fam_pop_ok else None,
                "p_value": round(float(side_p), 8) if side_p is not None else None,
                "analytic_p_value": round(float(side_p), 8) if side_p is not None else None,
                "q_value": round(float(side_q), 6) if side_q is not None else None,
                "analytic_q_value": round(float(side_q), 6) if side_q is not None else None,
                "q_value_rho_0": round(float(q_r0), 6) if q_r0 is not None else None,
                "q_value_rho_001": round(float(q_r001), 6) if q_r001 is not None else None,
                "q_value_rho_005": round(float(q_r005), 6) if q_r005 is not None else None,
                "internal_camera_df": c.get("cam_ref_df"),
                "internal_camera_vif": c.get("cam_ref_vif"),
                "internal_camera_t_stat": cam_t_out,
                "internal_camera_p_value": cam_p_out,
                "internal_camera_q_value": cam_q_out,
                "limma_camera_vif": c.get("cam_ref_vif"),
                "limma_camera_t_stat": cam_t_out,
                "limma_camera_p_value": cam_p_out,
                "limma_camera_q_value": cam_q_out,
                "empirical_permutation_p_value": round(float(side_perm_p), 6) if side_perm_p is not None else None,
                "empirical_permutation_q_value": round(float(side_perm_q), 6) if side_perm_q is not None else None,
                "min_achievable_permutation_p": min_achievable_p_out if (min_achievable_p_out := min_ach_perm_p) is not None else None,
                "min_single_driver_achievable_permutation_q": min_single_driver_q,
                "distinct_permutations_evaluated": dist_eval_count if side_perm_p is not None else None,
                "is_significant": is_sig,
                "weighted_mean_target_log2fc": round(mean_target_lfc, 4),
                "mean_target_shift_log2fc": round(mean_target_lfc, 4),
                "se_observed_mean_target_shift_log2fc": round(pop_mean_target_lfc, 4) if fam_pop_ok else None,
                "se_observed_concordant_targets": pop_concordant_count if fam_pop_ok else 0,
                "all_targets_descriptive_mean_shift_log2fc": round(all_mean_target_lfc, 4),
                "all_targets_concordant_count": all_concordant_count,
                "random_effects_mean_target_log2fc": round(float(re_shift_opt), 4) if re_shift_opt is not None else None,
                "per_donor_target_shifts": per_donor_str,
                "leave_one_donor_out_sign_flip": lodo_sign_flip,
                "influential_sign_flip_donors": ";".join(influential_donors),
                "baseline_pool_share_pct": round(fam_share_val * 100.0, 3),
                "evaluated_targets": int(c["tlist_len"]),
                "se_observed_targets": int(c["se_obs_targets_cnt"]),
                "se_observed_target_weight_share": round(float(c["se_obs_weight_share"]), 6),
                "background_se_observed_genes": int(c["bg_se_obs_cnt"]),
                "background_se_coverage_pct": round(float(c["bg_se_cov_pct"]), 2),
                "shifted_targets_count": len(explained),
                "top_explained_targets": "; ".join(top_genes),
                "explained_tf_regulators": "; ".join(top_tfs),
            }
            return row_dict, was_gated, within_enrichment_gated

        rows_out: list[dict[str, Any]] = []
        all_hyp_rows: list[dict[str, Any]] = []
        gated_absent: list[str] = []
        shadow_demoted_fams: list[str] = []
        sig_by_fam: dict[str, bool] = {}
        sig_by_hyp: dict[tuple[str, str], bool] = {}
        enrich_by_fam: dict[str, bool] = {}
        enrich_by_hyp: dict[tuple[str, str], bool] = {}
        per_donor_dict_by_fam: dict[str, dict[str, float]] = {}

        for idx, c in enumerate(raw_cands):
            row_gain, _wg_g, _weg_g = _build_directional_row(idx, c, "gain")
            row_loss, wg_l, weg_l = _build_directional_row(idx, c, "loss")
            all_hyp_rows.append(row_gain)
            all_hyp_rows.append(row_loss)
            fam_str = str(c["fam"])
            sig_by_hyp[(fam_str, "gain_of_function")] = bool(row_gain["is_significant"])
            sig_by_hyp[(fam_str, "loss_of_function")] = bool(row_loss["is_significant"])
            enrich_by_hyp[(fam_str, "gain_of_function")] = bool(row_gain["within_profile_enrichment_notable"])
            enrich_by_hyp[(fam_str, "loss_of_function")] = bool(row_loss["within_profile_enrichment_notable"])
            if float(c["z_gain_cal"]) >= float(c["z_loss_cal"]):
                chosen_row = dict(row_gain)
                if c["donor_shifts_gain"]:
                    per_donor_dict_by_fam[fam_str] = {k: round(v, 4) for k, v in c["donor_shifts_gain"].items()}
            else:
                chosen_row = dict(row_loss)
                if c["donor_shifts_loss"]:
                    per_donor_dict_by_fam[fam_str] = {k: round(v, 4) for k, v in c["donor_shifts_loss"].items()}
                if wg_l or (not (estimable_treatment_contrast and bool(c["fam_pop_estimable"])) and weg_l):
                    gated_absent.append(fam_str)
            if chosen_row.get("significance_basis") == "collinearity_shadow_of_stronger_driver":
                shadow_demoted_fams.append(f"{fam_str}->{chosen_row['collinearity_shadow_of']}")
            sig_by_fam[fam_str] = bool(chosen_row["is_significant"])
            enrich_by_fam[fam_str] = bool(chosen_row["within_profile_enrichment_notable"])
            rows_out.append(chosen_row)

        # Assign strictly descriptive within-profile enrichment_rank first
        enrich_order_rows = sorted(
            rows_out,
            key=lambda r: (
                -float(r["enrichment_z_score"]),
                -int(r["shifted_targets_count"]),
                str(r["seed_family"]),
                str(r["hypothesis_direction"]),
            ),
        )
        for idx_e, row_e in enumerate(enrich_order_rows, start=1):
            row_e["enrichment_rank"] = idx_e
        enrich_order_hyp = sorted(
            all_hyp_rows,
            key=lambda r: (
                -float(r["enrichment_z_score"]),
                -int(r["shifted_targets_count"]),
                str(r["seed_family"]),
                str(r["hypothesis_direction"]),
            ),
        )
        for idx_eh, row_eh in enumerate(enrich_order_hyp, start=1):
            row_eh["enrichment_rank"] = idx_eh

        static_sort_fn = lambda r: (
            0 if (r["hypothesis_direction"] == "gain_of_function" or bool(r["baseline_loss_supported"])) else 1,
            -float(r["static_wcs_z_score"]),
            str(r["seed_family"]),
            str(r["hypothesis_direction"]),
        )
        for idx_sw, row_sw in enumerate(sorted(rows_out, key=static_sort_fn), start=1):
            row_sw["static_wcs_rank"] = idx_sw
        for idx_swh, row_swh in enumerate(sorted(all_hyp_rows, key=static_sort_fn), start=1):
            row_swh["static_wcs_rank"] = idx_swh

        sort_key_fn = lambda r: (
            0 if r["is_significant"] else (1 if r.get("is_equivalence_group_significant") else 2),
            0 if (r["target_shift_significant"] and not r["is_collinearity_shadow"]) else 1,
            -float(r["concordance_z_score"]),
            -(
                float(r["joint_deconv_z_score"])
                if r.get("joint_deconv_z_score") is not None
                else (float(r["equivalence_group_z_score"]) if r.get("equivalence_group_z_score") is not None else -1e9)
            ),
            -float(r["raw_z_score"]),
            -float(r["enrichment_z_score"]),
            -int(r["shifted_targets_count"]),
            str(r["seed_family"]),
            str(r["hypothesis_direction"]),
        )
        rows_out.sort(key=sort_key_fn)
        for idx_r, row_r in enumerate(rows_out, start=1):
            row_r["rank"] = idx_r

        all_hyp_rows.sort(key=sort_key_fn)
        for idx_h, row_h in enumerate(all_hyp_rows, start=1):
            row_h["rank"] = idx_h

        # Summary SE inter-gene correlation sensitivity (`rho = 0.0, 0.01, 0.05`)
        rho_sensitivity_summary: dict[str, dict[str, Any]] | None = None
        if is_summary_se_mode:
            rho_sensitivity_summary = {}
            for rv, col_k in ((0.0, "q_value_rho_0"), (0.01, "q_value_rho_001"), (0.05, "q_value_rho_005")):
                sig_fams_r: list[str] = []
                for idx_rc, c_rc in enumerate(raw_cands):
                    if not bool(c_rc["fam_pop_estimable"]) or not c_rc["rho_z_by_val"] or not bool(c_rc.get("individual_identifiable", True)):
                        continue
                    rz_g, rz_l = c_rc["rho_z_by_val"][rv]
                    zg_r = rz_g / pop_ns_gain
                    zl_r = rz_l / pop_ns_loss
                    qg_r = float(rho_q_maps[rv].get((idx_rc, "gain"), 1.0))
                    ql_r = float(rho_q_maps[rv].get((idx_rc, "loss"), 1.0))
                    resid_rc = float(c_rc.get("residual_information_fraction", 1.0))
                    cq_rc_g = cond_q_map.get((idx_rc, "gain"))
                    cq_rc_l = cond_q_map.get((idx_rc, "loss"))
                    jz_rc_g = float(c_rc["joint_z_gain"]) if c_rc.get("joint_z_gain") is not None else 0.0
                    jz_rc_l = float(c_rc["joint_z_loss"]) if c_rc.get("joint_z_loss") is not None else 0.0
                    uniq_ok_g = (resid_rc >= 0.50) or (cq_rc_g is not None and float(cq_rc_g) < 0.05 and jz_rc_g >= 2.0)
                    uniq_ok_l = (resid_rc >= 0.50) or (cq_rc_l is not None and float(cq_rc_l) < 0.05 and jz_rc_l >= 2.0)
                    ok_g = (
                        uniq_ok_g
                        and qg_r < 0.05
                        and zg_r >= 2.5
                        and float(c_rc["pop_mean_shift_gain"]) <= -0.08
                        and int(c_rc["se_obs_concordant_gain"]) >= 3
                        and (idx_rc, "gain") not in shadow_of_by_idx_side
                    )
                    ok_l = (
                        uniq_ok_l
                        and bool(c_rc.get("has_base_loss", float(c_rc["fam_share"]) > 0.0))
                        and ql_r < 0.05
                        and zl_r >= 2.5
                        and float(c_rc["pop_mean_shift_loss"]) >= 0.08
                        and int(c_rc["se_obs_concordant_loss"]) >= 3
                        and (idx_rc, "loss") not in shadow_of_by_idx_side
                    )
                    if ok_g or ok_l:
                        sig_fams_r.append(str(c_rc["fam"]))
                top1_r = rows_out[0] if rows_out else None
                rho_sensitivity_summary[f"{rv:.2f}"] = {
                    "assumedInterGeneCorrelation": rv,
                    "significantDriversCount": len(sig_fams_r),
                    "significantFamilies": sorted(sig_fams_r),
                    "top1SeedFamily": str(top1_r["seed_family"]) if top1_r else None,
                    "top1AnalyticQValue": top1_r[col_k] if top1_r else None,
                }

        # Internal CAMERA-style unweighted moderated-t comparison (`df = min(residual_df, G - 2)`)
        camera_ref_summary: dict[str, Any] | None = None
        if has_camera_ref and rows_out:
            mir_z_vec = [float(r["concordance_z_score"]) for r in rows_out if r.get("internal_camera_t_stat") is not None]
            cam_t_vec = [float(r["internal_camera_t_stat"]) for r in rows_out if r.get("internal_camera_t_stat") is not None]
            sp_cam = _ec._spearman_corr_pure(mir_z_vec, cam_t_vec) if len(mir_z_vec) >= 2 else None
            mir_sig_set = {str(r["seed_family"]) for r in rows_out if r["is_significant"]}
            cam_sig_set = {
                str(r["seed_family"])
                for r in rows_out
                if r.get("internal_camera_q_value") is not None
                and float(r["internal_camera_q_value"]) < 0.05
                and (r["hypothesis_direction"] == "gain_of_function" or bool(r["baseline_loss_supported"]))
            }
            jacc_cam = (len(mir_sig_set & cam_sig_set) / len(mir_sig_set | cam_sig_set)) if (mir_sig_set or cam_sig_set) else 1.0
            cam_top_row = max(
                rows_out,
                key=lambda r: float(r["internal_camera_t_stat"]) if r.get("internal_camera_t_stat") is not None else -1e9,
            )
            cam_df_out = min(max(1, int(design_residual_df or 1)), max(1, n_g - 2))
            ext_limma_raw = payload.get("externalLimmaCameraResults")
            ext_limma_verified = False
            ext_limma_concordance: dict[str, Any] | None = None
            if isinstance(ext_limma_raw, dict) and ext_limma_raw:
                ext_t_pairs: list[tuple[float, float]] = []
                ext_dir_agree = 0
                ext_matched = 0
                for r_o in rows_out:
                    f_s = str(r_o["seed_family"])
                    if f_s in ext_limma_raw and isinstance(ext_limma_raw[f_s], dict) and r_o.get("internal_camera_t_stat") is not None:
                        e_rec = ext_limma_raw[f_s]
                        if e_rec.get("t_stat") is not None:
                            t_int = float(r_o["internal_camera_t_stat"])
                            t_ext = float(e_rec["t_stat"])
                            ext_t_pairs.append((t_int, t_ext))
                            ext_matched += 1
                            if (t_int >= 0.0 and t_ext >= 0.0) or (t_int < 0.0 and t_ext < 0.0):
                                ext_dir_agree += 1
                if ext_matched >= 1:
                    ext_limma_verified = True
                    sp_ext = (
                        _ec._spearman_corr_pure([x[0] for x in ext_t_pairs], [x[1] for x in ext_t_pairs])
                        if len(ext_t_pairs) >= 2
                        else 1.0
                    )
                    ext_limma_concordance = {
                        "matchedFamilies": ext_matched,
                        "directionAgreementCount": ext_dir_agree,
                        "spearmanTStatisticCorrelation": round(sp_ext, 6) if sp_ext is not None else None,
                    }
            camera_ref_summary = {
                "applicable": True,
                "referenceMethod": "internal_camera_moderated_t",
                "referenceMethodLabel": "CAMERA型内部比較 (Python実装)",
                "externalLimmaVerified": ext_limma_verified,
                "externalLimmaConcordance": ext_limma_concordance,
                "residualDegreesOfFreedom": design_residual_df,
                "cameraDegreesOfFreedom": cam_df_out,
                "spearmanStatisticCorrelation": round(sp_cam, 6) if sp_cam is not None else None,
                "mirageSignificantCount": len(mir_sig_set),
                "internalCameraSignificantCount": len(cam_sig_set),
                "limmaCameraSignificantCount": len(cam_sig_set),
                "significantSetJaccard": round(jacc_cam, 4),
                "top1FamilyMirage": str(rows_out[0]["seed_family"]),
                "top1FamilyInternalCamera": str(cam_top_row["seed_family"]),
                "top1FamilyLimmaCamera": str(cam_top_row["seed_family"]),
                "top1Agreement": str(rows_out[0]["seed_family"]) == str(cam_top_row["seed_family"]),
            }

        donor_het_summary: dict[str, Any] | None = None
        if paired_donor_order and rows_out:
            top0 = rows_out[0]
            donor_het_summary = {
                "estimandMode": resolved_estimand_mode,
                "donorAggregationMode": resolved_donor_aggregation,
                "pairedDonorCount": len(paired_donor_order),
                "pairedDonors": list(paired_donor_order),
                "biosampleCountsByDonor": biosample_counts_by_donor,
                "topDriverSeedFamily": str(top0["seed_family"]),
                "topDriverMeanTargetLog2fc": top0["weighted_mean_target_log2fc"],
                "topDriverRandomEffectsMeanTargetLog2fc": top0["random_effects_mean_target_log2fc"],
                "topDriverPerDonorShifts": per_donor_dict_by_fam.get(str(top0["seed_family"]), {}),
                "topDriverLeaveOneDonorOutSignFlip": bool(top0["leave_one_donor_out_sign_flip"]),
                "topDriverInfluentialSignFlipDonors": (
                    [x for x in str(top0["influential_sign_flip_donors"]).split(";") if x]
                ),
                "anyEvaluatedFamilyLodoSignFlipCount": sum(1 for r in rows_out if r["leave_one_donor_out_sign_flip"]),
                "perDonorTargetShiftsByFamily": per_donor_dict_by_fam,
            }

        eq_groups_summary_list: list[dict[str, Any]] = []
        seen_eq_grp_ids: set[str] = set()
        for r_eq in rows_out:
            gid_eq = r_eq.get("equivalence_group_id")
            if gid_eq and gid_eq not in seen_eq_grp_ids:
                seen_eq_grp_ids.add(str(gid_eq))
                eq_groups_summary_list.append(
                    {
                        "equivalenceGroupId": str(gid_eq),
                        "members": [m.strip() for m in str(r_eq.get("equivalence_group_members") or "").split(";") if m.strip()],
                        "hypothesisDirection": r_eq.get("hypothesis_direction"),
                        "groupBeta": r_eq.get("equivalence_group_beta"),
                        "groupZScore": r_eq.get("equivalence_group_z_score"),
                        "groupQValue": r_eq.get("equivalence_group_q_value"),
                        "groupPermutationPValue": r_eq.get("equivalence_group_permutation_p_value"),
                        "groupPermutationQValue": r_eq.get("equivalence_group_permutation_q_value"),
                        "groupMinPermutationP": r_eq.get("equivalence_group_min_permutation_p"),
                        "isGroupPermutationSupported": bool(r_eq.get("is_equivalence_group_permutation_supported")),
                        "isGroupSignificant": bool(r_eq.get("is_equivalence_group_significant")),
                    }
                )

        collinear_clusters_d6: list[list[str]] = [
            list(grp_d["members"])
            for grp_d in eq_groups_summary_list
            if len(grp_d.get("members") or ()) >= 2
        ]
        if not collinear_clusters_d6:
            seen_pair_d6: set[tuple[str, str]] = set()
            for idx_d6, c_d6 in enumerate(raw_cands):
                fk_d6 = str(c_d6["fam"])
                for nbr_i_d6, jac_d6 in high_overlap_neighbors[idx_d6]:
                    if float(jac_d6) >= 0.45:
                        nb_fk = str(raw_cands[nbr_i_d6]["fam"])
                        pk_d6 = (min(fk_d6, nb_fk), max(fk_d6, nb_fk))
                        if pk_d6 not in seen_pair_d6:
                            seen_pair_d6.add(pk_d6)
                            collinear_clusters_d6.append([pk_d6[0], pk_d6[1]])
        fam_tgt_w_d6: dict[str, dict[str, float]] = {
            str(fk_w): {str(gn_w): float(wt_w) for gn_w, wt_w, _sc_w in t_entries_w}
            for fk_w, t_entries_w in family_targets.items()
        }
        collinear_disambig_plans = (
            _ec.design_collinear_subspace_disambiguation(
                collinear_clusters_d6[:8],
                fam_tgt_w_d6,
                control_measured_tpm,
                gene_se=obs_se_vec if obs_se_vec else None,
            )
            if collinear_clusters_d6
            else []
        )

        joint_deconv_summary = {
            "method": "pre_regularization_rank_moore_penrose_wls_deconvolution_with_correlated_sandwich",
            "preRegularizationRank": pre_reg_rank,
            "preRegularizationRankDeficient": pre_reg_rank_deficient,
            "distinctEquivalenceGroupsEvaluated": len(eq_groups_members_idx),
            "collinearEquivalenceGroups": eq_groups_summary_list,
            "collinearDisambiguationPlans": collinear_disambig_plans,
            "ridgeDiagonalFraction": ridge_frac_deconv,
            "residualCorrelationShrinkageAlpha": round(sand_alpha_cor, 4),
            "familiesDeconvolved": n_fams_eval,
            "admissibleDirectionalHypotheses": tot_hyp_scope,
            "allDirectionalHypotheses": len(all_hyp_rows),
            "moderatedTDegreesOfFreedom": pop_t_df,
            "collinearityShadowPairsCount": len(shadow_demoted_fams),
            "collinearityShadowPairs": shadow_demoted_fams,
            "topJointDeconvFamily": str(rows_out[0]["seed_family"]) if rows_out else None,
        }

        return {
            "driver_rows": rows_out,
            "all_hypothesis_rows": all_hyp_rows,
            "minimum_analytic_q": min(q_map.values(), default=None),
            "candidates_evaluated": len(raw_cands),
            "pop_estimable_family_count": len(estimable_pop_cands),
            "se_observed_gene_count": len(se_observed_genes),
            "min_target_threshold": min_target_threshold,
            "excluded_below_threshold_fams": excluded_below_threshold_fams,
            "directional_hypotheses_evaluated": len(all_hyp_rows),
            "admissible_directional_hypotheses": tot_hyp_scope,
            "covariate_adjusted": cov_adj,
            "null_scale_gain": ns_gain,
            "null_scale_loss": ns_loss,
            "gated_baseline_absent_loss": gated_absent,
            "shadow_demoted_fams": shadow_demoted_fams,
            "joint_deconv_summary": joint_deconv_summary,
            "silenced_by_family": silenced_by_fam,
            "sig_by_fam": sig_by_fam,
            "sig_by_hyp": sig_by_hyp,
            "enrich_by_fam": enrich_by_fam,
            "enrich_by_hyp": enrich_by_hyp,
            "rho_sensitivity_summary": rho_sensitivity_summary,
            "camera_ref_summary": camera_ref_summary,
            "donor_het_summary": donor_het_summary,
            "min_single_driver_q": min_single_driver_q,
            "single_hyp_p005_ok": single_hyp_p005_ok,
            "single_driver_fdr_achievable": single_driver_fdr_achievable,
            "fdr_perm_sufficient": fdr_perm_sufficient,
        }

    ref_eval = _evaluate_scope(None, None, None)
    sample_eval = (
        _evaluate_scope(merged_iso_ratios, merged_utr_profiles, merged_site_ratios)
        if has_any_sample_utr
        else ref_eval
    )
    primary_eval = sample_eval if active_target_scope == "sample_isoform_weighted" else ref_eval
    pop_estimable_fam_cnt = int(primary_eval["pop_estimable_family_count"])
    se_obs_gene_cnt = int(primary_eval["se_observed_gene_count"])
    if (
        statistical_input_mode in {"effect_size_and_se", "tpm_with_se"}
        and estimable_treatment_contrast
        and pop_estimable_fam_cnt == 0
    ):
        estimable_treatment_contrast = False
        population_inference_status = "unestimable_insufficient_observed_se_coverage"
        permutation_design_summary["estimableTreatmentContrast"] = False
        for r_upd in list(primary_eval["driver_rows"]) + list(primary_eval["all_hypothesis_rows"]):
            r_upd["population_inference_status"] = population_inference_status
        obs_warnings.insert(
            0,
            f"SE観測被覆不足エラー [unestimable_insufficient_observed_se_coverage]: 共通遺伝子 {len(common_genes)}件のうち"
            f"有効なSE観測があるのは {se_obs_gene_cnt}件のみであり、SE既知標的 ≥3件（重み被覆 ≥50%）かつ背景SE被覆 ≥20%（≥10件）を"
            "満たす候補ファミリーが0件のため、欠測SEの中央値補完は行わず集団q値は評価不能 (None) としました（プロファイル内濃縮順位のみ出力）。",
        )
    permutation_design_summary["directionalHypothesesTested"] = int(primary_eval["admissible_directional_hypotheses"])
    permutation_design_summary["allDirectionalHypothesesEvaluated"] = int(primary_eval["directional_hypotheses_evaluated"])
    permutation_design_summary["minSingleDriverAchievablePermutationQ"] = primary_eval["min_single_driver_q"]
    permutation_design_summary["singleHypothesisP005Achievable"] = bool(primary_eval["single_hyp_p005_ok"])
    permutation_design_summary["permAlpha005Attainable"] = bool(primary_eval["single_hyp_p005_ok"])
    permutation_design_summary["singleDriverFdr005Achievable"] = bool(primary_eval["single_driver_fdr_achievable"])
    permutation_design_summary["fdrResolutionSufficient"] = bool(primary_eval["fdr_perm_sufficient"])

    sample_sig_map: dict[str, bool] = sample_eval["sig_by_fam"]
    ref_sig_map: dict[str, bool] = ref_eval["sig_by_fam"]
    sample_hyp_sig_map: dict[tuple[str, str], bool] = sample_eval["sig_by_hyp"]
    ref_hyp_sig_map: dict[tuple[str, str], bool] = ref_eval["sig_by_hyp"]
    sample_enrich_map: dict[str, bool] = sample_eval["enrich_by_fam"]
    ref_enrich_map: dict[str, bool] = ref_eval["enrich_by_fam"]
    sample_hyp_enrich_map: dict[tuple[str, str], bool] = sample_eval["enrich_by_hyp"]
    ref_hyp_enrich_map: dict[tuple[str, str], bool] = ref_eval["enrich_by_hyp"]
    silenced_by_family: Counter[str] = sample_eval["silenced_by_family"]
    isoform_silenced_total_pairs = int(sum(silenced_by_family.values()))
    if estimable_treatment_contrast:
        isoform_only_ref_families = sorted(
            f for f, is_ref_sig in ref_sig_map.items() if is_ref_sig and not sample_sig_map.get(f, False)
        )
        isoform_only_sample_families = sorted(
            f for f, is_sam_sig in sample_sig_map.items() if is_sam_sig and not ref_sig_map.get(f, False)
        )
    else:
        isoform_only_ref_families = sorted(
            f for f, is_ref_en in ref_enrich_map.items() if is_ref_en and not sample_enrich_map.get(f, False)
        )
        isoform_only_sample_families = sorted(
            f for f, is_sam_en in sample_enrich_map.items() if is_sam_en and not ref_enrich_map.get(f, False)
        )

    def _annotate_scope_fields(target_list: list[dict[str, Any]], use_hyp_map: bool = False) -> None:
        for row in target_list:
            fam_str = str(row["seed_family"])
            if use_hyp_map:
                hkey = (fam_str, str(row["hypothesis_direction"]))
                s_sig = bool(sample_hyp_sig_map.get(hkey, False))
                r_sig = bool(ref_hyp_sig_map.get(hkey, False))
                s_en = bool(sample_hyp_enrich_map.get(hkey, False))
                r_en = bool(ref_hyp_enrich_map.get(hkey, False))
            else:
                s_sig = bool(sample_sig_map.get(fam_str, False))
                r_sig = bool(ref_sig_map.get(fam_str, False))
                s_en = bool(sample_enrich_map.get(fam_str, False))
                r_en = bool(ref_enrich_map.get(fam_str, False))
            s_ref_flag = s_sig if estimable_treatment_contrast else s_en
            r_ref_flag = r_sig if estimable_treatment_contrast else r_en
            if s_ref_flag and r_ref_flag:
                scope_summary = "both_sample_and_reference_db"
            elif s_ref_flag:
                scope_summary = "sample_isoform_weighted_only"
            elif r_ref_flag:
                scope_summary = "reference_db_unadjusted_only"
            else:
                scope_summary = "not_significant"
            row["target_score_scope"] = active_target_scope
            row["sample_isoform_significant"] = s_sig
            row["reference_db_significant"] = r_sig
            row["sample_isoform_enrichment_notable"] = s_en
            row["reference_db_enrichment_notable"] = r_en
            row["significance_scope_summary"] = scope_summary
            row["isoform_silenced_targets"] = int(silenced_by_family.get(fam_str, 0))

    driver_rows = list(primary_eval["driver_rows"])
    all_hypothesis_rows = list(primary_eval["all_hypothesis_rows"])
    _annotate_scope_fields(driver_rows, use_hyp_map=False)
    _annotate_scope_fields(all_hypothesis_rows, use_hyp_map=True)

    covariate_adjusted = bool(primary_eval["covariate_adjusted"])
    null_scale_gain = float(primary_eval["null_scale_gain"])
    null_scale_loss = float(primary_eval["null_scale_loss"])
    gated_baseline_absent_loss = list(primary_eval["gated_baseline_absent_loss"])
    shadow_demoted_out = list(primary_eval["shadow_demoted_fams"])
    joint_deconv_out = primary_eval["joint_deconv_summary"]
    candidates_evaluated_count = int(primary_eval["candidates_evaluated"])
    min_target_threshold_out = int(primary_eval["min_target_threshold"])
    excluded_below_threshold_list = list(primary_eval["excluded_below_threshold_fams"])
    directional_hypotheses_count = int(primary_eval["admissible_directional_hypotheses"])
    rho_sensitivity_out = primary_eval["rho_sensitivity_summary"]
    camera_ref_out = primary_eval["camera_ref_summary"]
    donor_het_out = primary_eval["donor_het_summary"]

    sig_count = sum(1 for r in driver_rows if r["is_significant"])
    eq_group_sig_ids = sorted(
        {str(r["equivalence_group_id"]) for r in driver_rows if r.get("is_equivalence_group_significant") and r.get("equivalence_group_id")}
    )
    eq_group_sig_detected = len(eq_group_sig_ids) > 0
    target_shift_sig_count = sum(1 for r in driver_rows if r["target_shift_significant"])
    sig_detected = sig_count > 0
    profile_enrich_count = sum(1 for r in driver_rows if r["within_profile_enrichment_notable"])
    profile_enrich_detected = profile_enrich_count > 0
    if eq_group_sig_ids:
        preview_eq = ", ".join(eq_group_sig_ids[:4]) + ("..." if len(eq_group_sig_ids) > 4 else "")
        obs_warnings.insert(
            0,
            f"同値ファミリー群検出・個別識別不能 [group_detected_individually_unidentifiable]: シードファミリー群 ({preview_eq}) は"
            "共変量除去後の重み付き観測標的列が数学的に識別不能（正則化前ランク欠損）なため、群全体としては有意と判定しつつ、"
            "個別の conditional_q_value=NA・is_significant=False としました。",
        )
    if shadow_demoted_out:
        preview_sh = ", ".join(shadow_demoted_out[:5]) + ("..." if len(shadow_demoted_out) > 5 else "")
        obs_warnings.insert(
            0,
            f"同時デコンボリューション共線性除外 [collinearity_shadow_of_stronger_driver]: 標的重複の高いファミリー ({preview_sh}) は"
            "単独検定では見かけ上有意でしたが、多ファミリー同時回帰の条件付き検定で有意性を失ったため影候補として分離しました。",
        )
    if donor_het_out and donor_het_out.get("topDriverLeaveOneDonorOutSignFlip"):
        inf_d_str = ", ".join(donor_het_out.get("topDriverInfluentialSignFlipDonors") or [])
        obs_warnings.insert(
            0,
            f"ドナー間異質性・符号反転警告 [leave_one_donor_out_sign_flip]: 首位ファミリー ({donor_het_out['topDriverSeedFamily']}) は"
            f"特定ドナー ({inf_d_str}) を除外すると平均標的応答の符号が変化/消失します。per_donor_target_shifts を必ず確認してください。",
        )
    if isoform_only_ref_families:
        preview_iso = ", ".join(isoform_only_ref_families[:5]) + (
            "..." if len(isoform_only_ref_families) > 5 else ""
        )
        if active_target_scope == "sample_isoform_weighted":
            obs_warnings.insert(
                0,
                f"試料別アイソフォーム使用率による除外: シードファミリー ({preview_iso}) は参照DB標準スコア全体では上位濃縮/有意となりますが、"
                "本試料の geneIsoformRatios (3'UTR利用率) を共有適用した結果、有効標的が消失/減弱したため非該当となりました。",
            )
        else:
            obs_warnings.insert(
                0,
                f"参照DB全体スコープ注記 [reference_db_unadjusted]: シードファミリー ({preview_iso}) は参照DB標準スコア全体でのみ上位濃縮/有意であり、"
                "本試料の geneIsoformRatios を適用した試料別有効標的集合では非該当です（significance_scope_summary=reference_db_unadjusted_only）。",
            )
    if gated_baseline_absent_loss:
        preview_gated = ", ".join(gated_baseline_absent_loss[:5]) + ("..." if len(gated_baseline_absent_loss) > 5 else "")
        obs_warnings.insert(
            0,
            f"基準時未発現ファミリー機能喪失ゲート: シードファミリー ({preview_gated}) は標的群の上昇が見られますが、"
            "基準入力でのファミリーシェアが 0% のため、機能喪失候補からは除外しました（標的群整合度と機能喪失仮説を分離出力）。",
        )
    if estimable_treatment_contrast and not sig_detected and not eq_group_sig_detected:
        obs_warnings = [
            "陰性対照 / 有意ドライバー未検出ゲート: 全シードファミリーにおいて基準発現整合かつ集団・測定不確かさ伝播後 BH-FDR q < 0.05 (|Z| ≥ 2.5) を満たす"
            "有意ドライバーファミリーは検出されませんでした（非miRNA経路主導の変化、基準未発現ファミリー、または標準誤差/反復間ノイズが効果量を上回る可能性があります）。"
        ] + obs_warnings
    if measured_zero_in_obs > 0 or measured_zero_in_ctrl > 0 or unmeasured_in_obs_excluded > 0 or unmeasured_in_replicates_excluded > 0:
        obs_warnings.append(
            f"ゼロ発現保持・未測定分離集計: 明示的に測定された処置後TPM=0遺伝子 {measured_zero_in_obs}件・"
            f"Control TPM=0遺伝子 {measured_zero_in_ctrl}件を検定に保持し、"
            f"未測定遺伝子（処置後未記載 {unmeasured_in_obs_excluded}件・反復間一部欠測 {unmeasured_in_replicates_excluded}件）をゼロ補完せず除外しました。"
        )
    obs_warnings.append(
        "統計・識別範囲の注記: プロファイル内標的濃縮順位 (enrichment_rank / within_profile_enrichment_q_value) と、"
        "反復・測定SEの絶対不確かさを伝播した試料/集団レベルの有意性 (analytic_q_value / empirical_permutation_p_value) を分離出力しています。"
    )

    filename = f"reverse_mirage_drivers_{option_run_id}.csv"
    all_hyp_filename = f"reverse_mirage_all_hypotheses_{option_run_id}.csv"
    provenance_obj, prov_filename = _ec.build_option_provenance(
        db_path,
        results_root,
        state,
        "reverse_mirage",
        option_run_id,
        {
            "observedSource": source_label,
            "observedInputProvenance": obs_input_provenance,
            "applicabilityScope": applicability_scope,
            "validationMaturityTier": "statistical_driver_inference",
            "statisticalInputMode": statistical_input_mode,
            "estimandMode": resolved_estimand_mode,
            "donorAggregationMode": resolved_donor_aggregation,
            "donorAggregationMethod": resolved_donor_aggregation,
            "populationInferenceStatus": population_inference_status,
            "assumedInterGeneCorrelation": (
                assumed_inter_gene_corr if statistical_input_mode in {"effect_size_and_se", "tpm_with_se"} else None
            ),
            "assumedCorrelationSensitivity": rho_sensitivity_out,
            "cameraReferenceComparison": camera_ref_out,
            "donorHeterogeneitySummary": donor_het_out,
            "jointDeconvolutionSummary": joint_deconv_out,
            "designIdentifiability": design_identifiability,
            "estimableTreatmentContrast": estimable_treatment_contrast,
            "permutationSeed": perm_seed_int,
            "permutationsEvaluated": len(perm_trt_index_tuples),
            "permutationDesignSummary": permutation_design_summary,
            "commonGenes": len(common_genes),
            "unmeasuredInReplicatesExcluded": unmeasured_in_replicates_excluded,
            "unmappedIdentifiersExcluded": unmapped_identifiers_excluded,
            "minTargetCountThreshold": min_target_threshold_out,
            "excludedBelowMinTargetsFamilyCount": len(excluded_below_threshold_list),
            "candidatesEvaluated": candidates_evaluated_count,
            "directionalHypothesesEvaluated": directional_hypotheses_count,
            "allDirectionalHypothesesEvaluated": int(primary_eval["directional_hypotheses_evaluated"]),
            "covariateDeconfounded": covariate_adjusted,
            "targetScoreScope": active_target_scope,
            "utrUsageMode": utr_usage_mode,
            "isoformAdjustedGeneCount": len(
                set(merged_iso_ratios or {}) | set(merged_utr_profiles or {}) | set(merged_site_ratios or {})
            ),
            "isoformSilencedTargetPairs": isoform_silenced_total_pairs,
        },
        conn=conn,
        db_content_hash=pinned_db_hash,
        validation_maturity_tier="statistical_driver_inference",
        write_disk=not bool(payload.get("_skipDiskCsv")),
    )
    csv_cols_reverse = [
        "rank",
        "enrichment_rank",
        "static_wcs_rank",
        "static_wcs_z_score",
        "estimand_mode",
        "population_inference_status",
        "independent_units_summary",
        "evaluability_status",
        "residual_degrees_of_freedom",
        "moderated_t_degrees_of_freedom",
        "total_exchangeable_allocations",
        "seed_family",
        "hypothesis_direction",
        "inferred_direction",
        "inferred_label",
        "enrichment_z_score",
        "within_profile_enrichment_p_value",
        "within_profile_enrichment_q_value",
        "within_profile_enrichment_notable",
        "within_profile_target_shift_notable",
        "population_z_score",
        "analytic_q_value",
        "joint_deconv_beta",
        "joint_deconv_z_score",
        "conditional_p_value",
        "conditional_q_value",
        "conditional_perm_p_value",
        "conditional_perm_q_value",
        "individual_identifiable",
        "nullspace_dependent",
        "equivalence_group_id",
        "equivalence_group_members",
        "equivalence_group_size",
        "equivalence_group_beta",
        "equivalence_group_z_score",
        "equivalence_group_p_value",
        "equivalence_group_q_value",
        "equivalence_group_permutation_p_value",
        "equivalence_group_permutation_q_value",
        "equivalence_group_min_permutation_p",
        "is_equivalence_group_permutation_supported",
        "is_equivalence_group_significant",
        "is_group_significant",
        "unique_observed_target_count",
        "unique_observed_target_weight_share",
        "residual_information_fraction",
        "unique_signal_identifiable",
        "max_target_overlap_jaccard",
        "most_overlapping_family",
        "is_collinearity_shadow",
        "collinearity_shadow_of",
        "q_value_rho_0",
        "q_value_rho_001",
        "q_value_rho_005",
        "internal_camera_df",
        "internal_camera_vif",
        "internal_camera_t_stat",
        "internal_camera_p_value",
        "internal_camera_q_value",
        "limma_camera_vif",
        "limma_camera_t_stat",
        "limma_camera_p_value",
        "limma_camera_q_value",
        "empirical_permutation_p_value",
        "empirical_permutation_q_value",
        "min_achievable_permutation_p",
        "min_single_driver_achievable_permutation_q",
        "significance_basis",
        "significance_basis_label",
        "is_significant",
        "design_identifiability",
        "target_score_scope",
        "sample_isoform_significant",
        "reference_db_significant",
        "sample_isoform_enrichment_notable",
        "reference_db_enrichment_notable",
        "significance_scope_summary",
        "isoform_silenced_targets",
        "target_shift_significant",
        "target_shift_direction",
        "target_shift_q_value",
        "baseline_loss_supported",
        "baseline_mirna_status",
        "hypothesis_support",
        "q_value",
        "p_value",
        "analytic_p_value",
        "distinct_permutations_evaluated",
        "concordance_z_score",
        "raw_z_score",
        "camera_vif",
        "weighted_mean_target_log2fc",
        "mean_target_shift_log2fc",
        "se_observed_mean_target_shift_log2fc",
        "se_observed_concordant_targets",
        "all_targets_descriptive_mean_shift_log2fc",
        "all_targets_concordant_count",
        "random_effects_mean_target_log2fc",
        "per_donor_target_shifts",
        "leave_one_donor_out_sign_flip",
        "influential_sign_flip_donors",
        "family_member_count",
        "identifiability_status",
        "expressed_family_members",
        "candidate_mature_mirnas",
        "highest_baseline_member",
        "representative_miRNA",
        "baseline_pool_share_pct",
        "evaluated_targets",
        "se_observed_targets",
        "se_observed_target_weight_share",
        "background_se_observed_genes",
        "background_se_coverage_pct",
        "shifted_targets_count",
        "top_explained_targets",
        "explained_tf_regulators",
    ]
    skip_disk_rev = bool(payload.get("_skipDiskCsv"))
    if not skip_disk_rev:
        _ec.write_csv(results_root / job_id / filename, csv_cols_reverse, driver_rows)
        _ec.write_csv(results_root / job_id / all_hyp_filename, csv_cols_reverse, all_hypothesis_rows)
    return {
        "jobId": job_id,
        "optionRunId": option_run_id,
        "status": "completed",
        "option": "reverse_mirage",
        "validationMaturityTier": "statistical_driver_inference",
        "observedSource": source_label,
        "observedInputProvenance": obs_input_provenance,
        "applicabilityScope": applicability_scope,
        "domainClassification": applicability_scope["domainClassification"],
        "inValidatedPrimaryDomain": applicability_scope["inValidatedPrimaryDomain"],
        "statisticalInputMode": statistical_input_mode,
        "estimandMode": resolved_estimand_mode,
        "donorAggregationMode": resolved_donor_aggregation,
        "donorAggregationMethod": resolved_donor_aggregation,
        "residualDegreesOfFreedom": design_residual_df,
        "populationInferenceStatus": population_inference_status,
        "assumedInterGeneCorrelation": (
            assumed_inter_gene_corr if statistical_input_mode in {"effect_size_and_se", "tpm_with_se"} else None
        ),
        "assumedCorrelationSensitivity": rho_sensitivity_out,
        "cameraReferenceComparison": camera_ref_out,
        "donorHeterogeneitySummary": donor_het_out,
        "jointDeconvolutionSummary": joint_deconv_out,
        "collinearityShadowDemotedFamilies": shadow_demoted_out,
        "equivalenceGroupSignificantDetected": eq_group_sig_detected,
        "significantEquivalenceGroupIds": eq_group_sig_ids,
        "collinearEquivalenceGroups": joint_deconv_out.get("collinearEquivalenceGroups", []),
        "collinearDisambiguationPlans": joint_deconv_out.get("collinearDisambiguationPlans", []),
        "designIdentifiability": design_identifiability,
        "estimableTreatmentContrast": estimable_treatment_contrast,
        "permutationSeed": perm_seed_int,
        "permutationsEvaluated": len(perm_trt_index_tuples),
        "distinctAllocationsEvaluated": int(permutation_design_summary.get("distinctAllocationsEvaluated") or 1),
        "permutationDesignSummary": permutation_design_summary,
        "utrUsageMode": utr_usage_mode,
        "targetScoreScope": active_target_scope,
        "sampleIsoformRatiosApplied": active_target_scope == "sample_isoform_weighted",
        "isoformAdjustedGeneCount": len(
            set(merged_iso_ratios or {}) | set(merged_utr_profiles or {}) | set(merged_site_ratios or {})
        ),
        "isoformSilencedTargetPairs": isoform_silenced_total_pairs,
        "significantFamiliesByTargetScope": {
            "sample_isoform_weighted": sorted(f for f, v in sample_sig_map.items() if v),
            "reference_db_unadjusted": sorted(f for f, v in ref_sig_map.items() if v),
        },
        "profileEnrichmentFamiliesByTargetScope": {
            "sample_isoform_weighted": sorted(f for f, v in sample_enrich_map.items() if v),
            "reference_db_unadjusted": sorted(f for f, v in ref_enrich_map.items() if v),
        },
        "isoformSilencedReferenceOnlyFamilies": isoform_only_ref_families,
        "isoformEnhancedSampleOnlyFamilies": isoform_only_sample_families,
        "provenance": provenance_obj,
        "commonGenes": len(common_genes),
        "measuredControlGenes": len(control_measured_tpm),
        "measuredObservedGenes": len(obs_tpm),
        "measuredZeroInObserved": measured_zero_in_obs,
        "measuredZeroInControl": measured_zero_in_ctrl,
        "unmeasuredInObservedExcluded": unmeasured_in_obs_excluded,
        "unmeasuredInReplicatesExcluded": unmeasured_in_replicates_excluded,
        "unmappedIdentifiersExcluded": unmapped_identifiers_excluded,
        "minTargetCountThreshold": min_target_threshold_out,
        "excludedBelowMinTargetsFamilyCount": len(excluded_below_threshold_list),
        "excludedBelowMinTargetsFamilies": excluded_below_threshold_list[:30],
        "covariateDeconfounded": covariate_adjusted,
        "nullDispersionScale": {
            "gain": round(null_scale_gain, 4),
            "loss": round(null_scale_loss, 4),
        },
        "profileEnrichmentCandidateDetected": profile_enrich_detected,
        "profileEnrichmentCandidatesCount": profile_enrich_count,
        "profileEnrichmentNotableCount": profile_enrich_count,
        "significantDriverDetected": sig_detected,
        "significantDriversCount": sig_count,
        "targetShiftSignificantCount": target_shift_sig_count,
        "gatedBaselineAbsentLossFamilies": gated_baseline_absent_loss,
        "identifiabilityNote": (
            "Primary inference unit is seed_family; mature paralogs sharing the same seed cannot be distinguished from 3'UTR mRNA shifts alone."
        ),
        "seObservedGeneCount": se_obs_gene_cnt,
        "populationEstimableFamilyCount": pop_estimable_fam_cnt,
        "statisticalScopeNote": (
            "Separates within-profile target-enrichment ranking (enrichment_rank / within_profile_enrichment_q_value) from "
            "scale-aware population/sample significance (analytic_q_value / empirical_permutation_p_value) without imputing missing SEs, "
            "compares replicate models against an internal CAMERA-style moderated-t reference (df = min(residual_df, G - 2)), "
            "and distinguishes donor_population_mean from treated_biosample_mean."
        ),
        "candidatesEvaluated": candidates_evaluated_count,
        "directionalHypothesesEvaluated": directional_hypotheses_count,
        "familyRankingRowCount": len(driver_rows),
        "allHypothesesRowCount": len(all_hypothesis_rows),
        **({"_minimumAnalyticQ": primary_eval["minimum_analytic_q"]} if skip_disk_rev else {}),
        "topDrivers": driver_rows[:20],
        "file": f"/api/results/{job_id}/{filename}",
        "familyRankingFile": f"/api/results/{job_id}/{filename}",
        "allHypothesesFile": f"/api/results/{job_id}/{all_hyp_filename}",
        "provenanceFile": f"/api/results/{job_id}/{prov_filename}",
        "files": {
            "familyRanking": f"/api/results/{job_id}/{filename}",
            "drivers": f"/api/results/{job_id}/{filename}",
            "allHypotheses": f"/api/results/{job_id}/{all_hyp_filename}",
            "provenance": f"/api/results/{job_id}/{prov_filename}",
        },
        "warnings": obs_warnings,
    }
