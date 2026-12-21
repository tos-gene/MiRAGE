"""Step-2 miRNA perturbation, post-perturbation AGO2-IP oracle, 5-channel counterfactual & 3-tab derepression engine."""
from __future__ import annotations

from collections import Counter, OrderedDict, defaultdict
import contextlib
import copy
import csv
import functools
import gzip
import hashlib
import io
import itertools
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import sqlite3
import struct
import sys
import tempfile
import threading
import time
from typing import Any
import uuid

from mirage_core._runtime import engine_proxy as _ec
from mirage_core.biophysics import (
    RAW_AMPLITUDE_MODES,
    CALIBRATED_DEGRADATION_GAIN,
    CALIBRATED_FREE_AGO2_ACTIVITY_SCALE,
    CALIBRATED_INDIRECT_GAIN,
    COOPERATIVE_CLOSE_SITE_MODES,
    COOP_CATALYTIC_BURST_BOLTZMANN,
    COOP_CATALYTIC_BURST_PROXIMATE,
    DEFAULT_AGO2_FOOTPRINT_NT,
    DEFAULT_CDS_DECOY_DEMAND_FRACTION,
    DEFAULT_COOP_STERIC_CLASH_NT,
    compile_batched_coop_newton_plan,
    compile_transfer_matrix_topology,
    cooperative_boltzmann_factor,
    eval_batched_coop_newton_step,
    eval_cooperative_transfer_matrix,
    eval_cooperative_transfer_matrix_with_adjacent_pairs,
    eval_subpop_all_marginal_ba_ratios,
    exact_adjacent_pair_cooccupancy_from_marginals,
    resolve_effective_steric_clash_gap_nt,
    resolve_interaction_horizon_nt,
    update_batched_coop_newton_plan_masses,
)
from mirage_core.types_and_constants import (
    AGO2_5P_NT_AFFINITY,
    DEFAULT_ACTIVE_MIRNA_FRACTION,
    DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE,
    DEFAULT_AGO2_LOADING_MODE,
    DEFAULT_AGO2_POOL_MODE,
    DEFAULT_AMPLITUDE_CALIBRATION_MODE,
    DEFAULT_APO_AGO2_TURNOVER_RATIO,
    DEFAULT_BACKGROUND_SINK_MODE,
    DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    DEFAULT_COUNTERFACTUAL_EQUILIBRIUM_MODE,
    DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    DEFAULT_MAX_MIRNA_MOLECULES,
    DEFAULT_MAX_MRNA_MOLECULES,
    DEFAULT_POST_BINDING_EFFICACY_MODE,
    DEFAULT_RANK_COUPLING_BETA,
    DEFAULT_REPRESSION_MODE,
    DEFAULT_REPRESSION_STRENGTH,
    DEFAULT_STOICHIOMETRY_RATIO,
    DEFAULT_TF_CASCADE_MODE,
    DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY,
    HUMAN_TF_REGULATORS,
    MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES,
    POST_TRANSCRIPTIONAL_AND_CELL_CYCLE_COFACTORS,
)

__all__ = [
    'run_option_mirna_perturbation',
]

def _tf_time_gate(hours: float, half_life: float) -> float:
    return math.expm1(-math.log(2.0) * hours / max(0.5, half_life)) ** 2


def _time_align_uncertainty(row, primary, total, hours, half_life, tf_active):
    """Use the nominal transient and a conservative envelope of the steady ranges.

    A scenario-specific survival fraction cannot in general be recovered from
    the published steady log ratio. At fixed half-life S_B <= 1 bounds the
    relaxation fraction between 1-exp(-k0*t) and 1. Sampled ranges remain
    conditional on the scenarios explored. No steady extremum is a t witness.
    """
    zero = hours == 0.0
    prim_point, total_point = round(primary, 8), round(total, 8)
    steady_primary = float(row.get("primary_ago2_log2fc") or 0.0)
    steady_total = float(row.get("log2_fold_change") or 0.0)
    p_lo = float(row.get("primary_isoform_min_log2fc", steady_primary))
    p_hi = float(row.get("primary_isoform_max_log2fc", steady_primary))
    slow = -math.expm1(-math.log(2.0) * hours / half_life)
    tf_weight = _tf_time_gate(hours, half_life) if tf_active else 0.0

    def envelope(lo, hi):
        def slow_effect(x):
            if slow == 1.0:
                return x
            return math.log1p(slow * math.expm1(math.log(2.0) * x)) / math.log(2.0)
        return (lo if lo <= 0 else slow_effect(lo), hi if hi >= 0 else slow_effect(hi))

    unique = row.get("isoform_bound_guarantee") in {"exact_unique_configuration", "explicit_transcripts_provided"}
    for prefix in ("primary_isoform", "isoform", "utr_only", "affinity", "apa_unmeasured", "locus_share"):
        lo_key, hi_key = prefix + "_min_log2fc", prefix + "_max_log2fc"
        if row.get(lo_key) is None or row.get(hi_key) is None:
            continue
        lo, hi = float(row[lo_key]), float(row[hi_key])
        is_primary = prefix == "primary_isoform"
        point = prim_point if is_primary else total_point
        steady = steady_primary if is_primary else steady_total
        single = (prefix == "locus_share" and row.get("locus_evaluated_grid_points") == 1)
        exact = zero or single or (unique and lo == hi and abs(lo-steady) <= 1e-8)
        if exact:
            low = high = point
        else:
            # Include rounding error of inputs stored at 6 to 8 decimal places.
            lo, hi = min(steady, lo)-1e-6, max(steady, hi)+1e-6
            if tf_active and not is_primary:
                # T = P + F. With no joint witness use the full interval
                # difference for F. Auxiliary sweeps without primary bounds
                # cannot establish a transient range in a TF cascade.
                if prefix not in ("isoform", "utr_only"):
                    row[lo_key] = row[hi_key] = None
                    if prefix == "locus_share":
                        row["locus_direction_robust"] = row["locus_interior_sign_flip"] = None
                    continue
                a, b = min(steady_primary, p_lo)-1e-6, max(steady_primary, p_hi)+1e-6
                low, high = envelope(a, b)
                low += (lo - b) * tf_weight
                high += (hi - a) * tf_weight
            else:
                low, high = envelope(lo, hi)
            low = math.floor(min(low, point) * 1e8) / 1e8
            high = math.ceil(max(high, point) * 1e8) / 1e8
        row[lo_key], row[hi_key] = low, high
        if prefix == "locus_share":
            row["locus_direction_robust"] = low > 1e-4 or high < -1e-4
            row["locus_interior_sign_flip"] = False if exact else None
        if prefix not in ("primary_isoform", "isoform", "utr_only"):
            continue
        if prefix != "utr_only":
            for side, value in (("min", low), ("max", high)):
                row[f"{prefix}_outer_{side}_log2fc"] = value if exact else None
                row[f"{prefix}_achieved_{side}_log2fc"] = point if exact else None
        row[prefix + "_sign_status"] = "sign_flip_excluded" if exact else "unresolved"
        row[prefix + "_candidate_1_5x_status"] = (
            ("robustly_included_1_5x" if abs(point) >= math.log2(1.5) else "robustly_excluded_1_5x")
            if exact else "unresolved"
        )
        if not is_primary:
            row[prefix + "_direction_robust"] = True if exact else "indeterminate"
            row[prefix + "_threshold_1_5x_robust"] = True if exact else "indeterminate"
            row[prefix + "_bound_guarantee"] = (
                "exact_zero_time" if zero else "exact_unique_configuration" if exact
                else "transient_envelope_evaluated_scenarios_only"
            )
    row["apa_assumption_dependent_1_5x"] = False if zero else None


def run_option_mirna_perturbation(db_path: Path, payload: dict[str, Any], results_root: Path) -> dict[str, Any]:
    job_id = str(payload.get("jobId") or "").strip()
    raw_effect = str(payload.get("effect") or "").strip()
    raw_mirna = str(payload.get("mirna") or "").strip()
    perturb_family = _ec.parse_bool_flag(payload.get("perturbFamily"), default=False)
    point_prediction_only_s2 = _ec.parse_bool_flag(payload.get("pointPredictionOnly"), default=False)
    raw_locus_id = str(payload.get("locusId") or "").strip() or None
    parsed_locus_share = _ec.parse_locus_share_param(payload.get("locusShare"))
    locus_share_mode = str(payload.get("locusShareMode") or "auto").strip().lower() or "auto"
    if not job_id or not raw_mirna:
        raise ValueError("jobId and mirna are required.")
    preset = _ec.parse_perturbation_preset(raw_effect)
    preset_code = str(preset["code"])
    preset_mode = str(preset.get("mode") or "fold")
    multiplier = float(preset["multiplier"]) if preset.get("multiplier") is not None else None
    occupancy = float(preset["occupancy"]) if preset.get("occupancy") is not None else None
    direction = str(preset["direction"])
    preset_label = str(preset["label"])
    tf_cascade_mode, tf_cascade_eta = _ec.parse_tf_cascade_eta(
        payload.get("tfCascadeMode"),
        float(preset.get("default_eta", 0.0)),
    )
    tf_cascade_control = str(payload.get("tfCascadeControl") or "normal").strip().lower() or "normal"
    if tf_cascade_control not in {"normal", "sign_flipped", "zero_tf"}:
        raise ValueError("tfCascadeControl must be 'normal', 'sign_flipped', or 'zero_tf'.")
    raw_masked_tf_drivers = payload.get("maskedTfDrivers")
    if isinstance(raw_masked_tf_drivers, str):
        masked_tf_drivers_pert = {
            _ec.normalize_gene_symbol(tok) for tok in re.split(r"[,;\s]+", raw_masked_tf_drivers) if _ec.normalize_gene_symbol(tok)
        } or None
    elif isinstance(raw_masked_tf_drivers, (list, tuple, set)):
        masked_tf_drivers_pert = {
            _ec.normalize_gene_symbol(str(tok)) for tok in raw_masked_tf_drivers if _ec.normalize_gene_symbol(str(tok))
        } or None
    else:
        masked_tf_drivers_pert = None
    option_run_id = uuid.uuid4().hex[:10]

    in_mem_state = payload.get("_inMemoryState")
    state = in_mem_state if isinstance(in_mem_state, dict) else _ec.load_analysis_state(results_root, job_id)
    with _ec._open_pinned_reference_snapshot(db_path) as (conn, _pinned_bundle, pinned_db_hash):
        _ec._check_state_with_pinned_conn(state, db_path, conn, pinned_db_hash)

        ctx_s2 = _ec.resolve_step2_execution_context(conn, state, payload)
        eff_cfg_step2 = ctx_s2["eff_cfg"]
        eff_hash_step2 = str(ctx_s2["eff_hash"])
        saved_cfg_a = ctx_s2["saved_cfg"]
        saved_hash_a = str(ctx_s2["saved_hash"])
        needs_recompute_a = bool(ctx_s2["needs_recompute_a"])
        overridden_cfg_fields = list(ctx_s2["overridden_fields"])

        eff_matching_mode = str(ctx_s2["matching_mode"])
        eff_max_mirna = int(ctx_s2["max_mirna_molecules"])
        eff_max_mrna = int(ctx_s2["max_mrna_molecules"])
        repression_mode = str(ctx_s2["repression_mode"])
        ago2_loading_mode = str(ctx_s2["ago2_loading_mode"])
        ago2_pool_mode = str(ctx_s2["ago2_pool_mode"])
        site_overlap_mode = ctx_s2["site_overlap_mode"]
        continuous_survival_formula = str(ctx_s2["continuous_survival_formula"])
        coupled_kinetic_calibration_mode = str(ctx_s2["coupled_kinetic_calibration_mode"])
        post_binding_efficacy_mode = str(ctx_s2["post_binding_efficacy_mode"])
        masked_target_mirnas = ctx_s2["masked_target_mirnas"]
        masked_site_keys = ctx_s2["masked_site_keys"]
        close_site_interaction_mode = str(ctx_s2["close_site_interaction_mode"])
        steric_exclusion_gap_nt = ctx_s2["steric_exclusion_gap_nt"]
        phys_cfg = ctx_s2["phys_cfg"]
        eff_ov_for_cf = str(phys_cfg["site_overlap_mode"])
        eff_steric_gap_for_cf = int(phys_cfg["steric_exclusion_gap_nt"])
        unindexed_guide_bg_sink = float(ctx_s2["unindexed_guide_bg_sink"])
        unindexed_guide_bg_sink_mode = str(ctx_s2["unindexed_guide_bg_sink_mode"])
        cf_equilibrium_mode = _ec.parse_counterfactual_equilibrium_mode(payload.get("counterfactualEquilibriumMode"))

        gene_isoform_ratios = ctx_s2["gene_isoform_ratios"]
        utr_isoform_profiles = ctx_s2["utr_isoform_profiles"]
        site_isoform_ratios = ctx_s2["site_isoform_ratios"]
        user_site_aff_overrides = ctx_s2["site_affinity_overrides"]
        raw_pert_utr_seqs = (
            payload.get("utrSequences")
            if payload.get("utrSequences") is not None
            else (
                payload.get("utrSequencesText")
                if payload.get("utrSequencesText") is not None
                else (payload.get("options") or {}).get("utrSequencesText")
            )
        )
        pert_utr_consolidation_meta: dict[str, dict[str, Any]] = {}
        parsed_pert_utr_seqs: list[dict[str, Any]] = []
        step2_supplied_utr_seqs = False
        if raw_pert_utr_seqs is not None and (not isinstance(raw_pert_utr_seqs, str) or raw_pert_utr_seqs.strip()):
            parsed_pert_utr_seqs = _ec.parse_utr_sequences_payload(raw_pert_utr_seqs)
            if parsed_pert_utr_seqs:
                step2_supplied_utr_seqs = True
                _, utr_isoform_profiles, pert_utr_consolidation_meta = _ec.consolidate_gene_utr_sequence_isoforms(
                    parsed_pert_utr_seqs,
                    utr_isoform_profiles=utr_isoform_profiles,
                    gene_isoform_ratios=gene_isoform_ratios,
                )
                _ec._annotate_verified_db_sites_on_utr_profiles(
                    conn,
                    _pinned_bundle,
                    utr_isoform_profiles,
                    pert_utr_consolidation_meta,
                )
                needs_recompute_a = True
        elif isinstance(state.get("utrConsolidationMeta"), dict) and state["utrConsolidationMeta"]:
            saved_seq_ents_s1 = state.get("utrSequenceEntries")
            if isinstance(saved_seq_ents_s1, list) and saved_seq_ents_s1:
                parsed_pert_utr_seqs = [dict(x) for x in saved_seq_ents_s1 if isinstance(x, dict)]
            explicit_step2_utr_genes: set[str] = set()
            raw_s2_utr_ov = (
                payload.get("utrIsoformProfiles")
                if payload.get("utrIsoformProfiles") is not None
                else (payload.get("options") or {}).get("utrIsoformProfiles")
            )
            if raw_s2_utr_ov is not None:
                parsed_s2_utr_only = _ec.parse_utr_isoform_profiles(raw_s2_utr_ov, allow_share_map_entries=True)
                if parsed_s2_utr_only:
                    explicit_step2_utr_genes = set(parsed_s2_utr_only.keys())
            for gn_cm, meta_cm in state["utrConsolidationMeta"].items():
                if isinstance(meta_cm, dict):
                    meta_copy = dict(meta_cm)
                    if str(gn_cm) in explicit_step2_utr_genes:
                        meta_copy["shareStatus"] = "explicit_shares"
                    pert_utr_consolidation_meta[str(gn_cm)] = meta_copy
        _ec.validate_site_affinity_overrides_against_utr_profiles(
            user_site_aff_overrides,
            utr_isoform_profiles,
            pert_utr_consolidation_meta,
        )

        utr_usage_mode = str(
            state.get("utrUsageMode")
            or ("explicit_utr_isoform_profile" if utr_isoform_profiles else "reference_db_default")
        )
        rank_coupling_beta = float(ctx_s2["rank_coupling_beta"])
        repression_strength = float(ctx_s2["repression_strength"])
        active_fraction = float(ctx_s2["active_mirna_fraction"])
        cellular_occ_obs_s2 = bool(ctx_s2.get("cellular_occupancy_observed", False))
        cds_decoy_s2 = float(ctx_s2.get("cds_decoy_demand_fraction", 0.0))
        seed_sponge_s2 = float(ctx_s2.get("nonconserved_seed_sponge_fraction", 0.0))
        amplitude_calibration_mode_s2 = str(ctx_s2.get("amplitude_calibration_mode", DEFAULT_AMPLITUDE_CALIBRATION_MODE))
        cal_direct_gain_s2 = float(ctx_s2.get("calibration_direct_gain", CALIBRATED_DEGRADATION_GAIN))
        cal_indirect_gain_s2 = float(ctx_s2.get("calibration_indirect_gain", CALIBRATED_INDIRECT_GAIN))
        cds_sponge_overlap_mode_s2 = str(ctx_s2.get("cds_sponge_overlap_mode", "non_overlapping_r07"))
        stoich_mode_s2 = str(ctx_s2.get("stoichiometry_mode", "fixed_canonical"))
        eff_stoich_for_cal_s2 = (
            (float(eff_max_mirna) / max(1.0, float(eff_max_mrna)))
            if stoich_mode_s2 not in {"fixed_canonical", "fixed", "canonical", "off"}
            else None
        )
        exec_seed = int(ctx_s2["seed"])
        legacy_ago2_ip_reconstructed = bool(
            ctx_s2["is_ago2_ip_input"]
            and not isinstance(state.get("baselineAgo2IpMeasurement"), dict)
            and _ec.parse_ago2_loading_mode(state.get("ago2LoadingMode")) != "linear"
        )
        if legacy_ago2_ip_reconstructed:
            needs_recompute_a = True

        _ec._normalize_state_numeric_maps_inplace(state)
        baseline_tpm = state.get("baselineTpm") or state.get("dataA") or {}
        if not baseline_tpm:
            raise ValueError("Data A was not found in base analysis state. Run the basic analysis again.")

        if (
            continuous_survival_formula == "coupled_steady_state_kinetic"
            and coupled_kinetic_calibration_mode == "baseline_calibrated"
            and not isinstance(state.get("baselineSubpopCalibrationDataA"), dict)
        ):
            needs_recompute_a = True

        coupled_snap_a_from_recomp: dict[str, Any] | None = None
        if needs_recompute_a:
            recomp_a = _ec.recompute_baseline_data_a_for_effective_config(
                conn,
                state,
                eff_cfg_step2,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                gene_isoform_ratios=gene_isoform_ratios,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                site_affinity_overrides=user_site_aff_overrides,
                include_coupled_snapshot=bool(phys_cfg["target_depletion"] and not point_prediction_only_s2),
            )
            correction_r = {str(k): float(v) for k, v in recomp_a["correction_r"].items()}
            data_a = {str(k): float(v) for k, v in recomp_a["data_a"].items()}
            matched_data_a = {str(k): int(v) for k, v in recomp_a["matched_data_a"].items()}
            repression_data_a = {str(k): float(v) for k, v in recomp_a["repression_data_a"].items()}
            repression_by_gene_mirna_a = {
                str(g): {str(m): float(val) for m, val in mdict.items()}
                for g, mdict in recomp_a["repression_by_gene_mirna_a"].items()
            }
            bound_ago2_data_a = {str(k): float(v) for k, v in recomp_a["bound_ago2_data_a"].items()}
            bound_ago2_by_mirna_a = {
                str(g): {str(m): float(val) for m, val in mdict.items()}
                for g, mdict in recomp_a["bound_ago2_by_mirna_a"].items()
            }
            corrected_virtual_mrna_a = float(recomp_a["corrected_virtual_mrna_a"])
            counterfactual_sites_a = recomp_a["counterfactual_sites_a"]
            survival_bounds_a = recomp_a["survival_bounds_a"]
            survival_factor_a = {str(k): float(v) for k, v in recomp_a["survival_factor_a"].items()}
            per_guide_eq_a = recomp_a["per_guide_eq_a"]
            baseline_subpop_cal_a: dict[str, dict[str, Any]] | None = recomp_a["baseline_subpop_cal_a"]
            base_weights = dict(recomp_a["base_weights"])
            base_mirna_weight_sum = float(recomp_a["base_mirna_weight_sum"])
            raw_base_weights = dict(recomp_a["raw_base_weights"])
            base_active_by_m = {str(k): int(v) for k, v in recomp_a["active_counts_by_mirna_a"].items()}
            coupled_snap_a_from_recomp = recomp_a.get("coupled_snap_a")
        else:
            # `[P2-4]` Zero-copy sharing of normalized immutable baseline state maps (`-180 ms` per Step-2 call)
            correction_r = state["correctionR"]
            data_a = state.get("dataA") or {}
            matched_data_a = state["matchedCountsDataA"]
            repression_data_a = state["repressionSumsDataA"]
            repression_by_gene_mirna_a = state["repressionByGeneMirnaDataA"]
            bound_ago2_data_a = (
                state["boundAgo2DataA"]
                if isinstance(state.get("boundAgo2DataA"), dict)
                else None
            )
            bound_ago2_by_mirna_a = (
                state["boundAgo2ByGeneMirnaDataA"]
                if isinstance(state.get("boundAgo2ByGeneMirnaDataA"), dict)
                else None
            )
            corrected_virtual_mrna_a = float(state["correctedVirtualMrnaMoleculesDataA"])
            counterfactual_sites_a = (
                state["counterfactualGeneSitesDataA"]
                if isinstance(state.get("counterfactualGeneSitesDataA"), dict)
                else None
            )
            survival_bounds_a = (
                state["survivalBoundsDataA"]
                if isinstance(state.get("survivalBoundsDataA"), dict)
                else {}
            )
            survival_factor_a = (
                state["survivalFactorDataA"]
                if isinstance(state.get("survivalFactorDataA"), dict)
                else {}
            )
            per_guide_eq_a = (
                state["perGuideEquilibriumDataA"]
                if isinstance(state.get("perGuideEquilibriumDataA"), dict)
                else {}
            )
            baseline_subpop_cal_a = (
                state["baselineSubpopCalibrationDataA"]
                if isinstance(state.get("baselineSubpopCalibrationDataA"), dict)
                else None
            )
            base_weights = state["mirnaWeights"]
            base_mirna_weight_sum = (
                float(state["baseMirnaWeightSum"])
                if state.get("baseMirnaWeightSum") is not None
                else math.fsum(max(0.0, v) for v in base_weights.values())
            )
            raw_base_weights = state.get("rawMirnaWeights") or state["mirnaWeights"]
            base_active_by_m = state["activeCountsByMirnaDataA"]

        if not data_a:
            raise ValueError("Data A was not found in base analysis state. Run the basic analysis again.")

        direct_target_genes: set[str] = set()

        raw_stage_override = str(payload.get("perturbationStage") or "").strip() or None
        locus_bound_sims: dict[str, dict[str, Any]] = {}
        plan = _ec.resolve_perturbation_plan_and_weights(
            conn,
            raw_mirna=raw_mirna,
            preset=preset,
            perturb_family=perturb_family,
            raw_locus_id=raw_locus_id,
            parsed_locus_share=parsed_locus_share,
            base_weights=base_weights,
            raw_base_weights=raw_base_weights,
            ago2_loading_mode=ago2_loading_mode,
            locus_share_mode=locus_share_mode,
            sister_arm_replicate_counts=payload.get("sisterArmReplicateCounts"),
            perturbation_stage_override=raw_stage_override,
        )
        canonical = str(plan["canonical"])
        families = list(plan["families"])
        family_members = list(plan["family_members"])
        perturb_family = bool(plan["perturb_family"])
        perturbed_members = list(plan["perturbed_members"])
        perturbation_stage = str(plan.get("perturbation_stage") or "total_mature_mirna")
        target_accessible_fractions: dict[str, float] | None = plan.get("target_accessible_fractions")
        per_arm_retention = plan["per_arm_retention"]
        deleted_loci_info = list(plan["deleted_loci_info"])
        locus_diagnostics = plan.get("locus_diagnostics")
        cluster_id = plan["cluster_id"]
        cluster_label = plan["cluster_label"]
        paralog_diagnostics = plan["paralog_diagnostics"]
        variant_weights = dict(plan["variant_weights"])
        extra_warnings = list(plan["warnings"])
        if overridden_cfg_fields:
            extra_warnings.append(
                f"モデル設定対称再評価注記 [symmetric_baseline_recomputed]: Step 2 でモデル設定 ({', '.join(overridden_cfg_fields)}) "
                "が指定されたため、基準状態 Data A も同一設定で再評価し、設定差による見かけの変動を排除しました。"
            )

        post_ip_res = _ec.parse_post_perturbation_ago2_ip(
            conn,
            payload.get("postPerturbationAgo2Ip"),
            raw_measured_flag=_ec.parse_bool_flag(payload.get("measuredPostAgo2Ip"), default=False),
            baseline_input_type=str(state["inputType"]),
            base_weights=base_weights,
            perturbed_members=perturbed_members,
            canonical=canonical,
        )
        post_loading_measured = bool(post_ip_res["measured"])
        post_ip_prov: dict[str, Any] | None = post_ip_res["provenance"]
        if post_ip_res["warnings"]:
            extra_warnings.extend(post_ip_res["warnings"])
        post_fixed_loaded_risc: dict[str, float] | None = None
        eff_active_fraction_b = active_fraction
        eff_occ_obs_b = cellular_occ_obs_s2
        rho_state = float(eff_max_mirna) / max(1.0, float(eff_max_mrna))
        if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES and per_guide_eq_a and rho_state > 0.0:
            raw_occ_a_eq = math.fsum(float(v.get("loadedAgo2PerMrna", 0.0)) for v in per_guide_eq_a.values()) / rho_state
            baseline_cell_occ_a = (
                min(1.0, max(1e-9, active_fraction if cellular_occ_obs_s2 else raw_occ_a_eq))
            )
        elif eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES:
            baseline_cell_occ_a = (
                min(1.0, max(1e-9, active_fraction))
                if cellular_occ_obs_s2
                else min(1.0, max(0.05, active_fraction))
            )
        else:
            baseline_cell_occ_a = active_fraction

        if post_loading_measured and post_ip_res["override_weights"] is not None:
            variant_weights = dict(post_ip_res["override_weights"])
            perturbation_stage = "ago2_loaded_guide"
            pi_b_emp: dict[str, float] = dict(post_ip_res.get("composition_by_mirna") or {})
            obs_occ_emp = post_ip_res.get("observed_cellular_occupancy")
            eff_cell_occ_b = float(obs_occ_emp) if obs_occ_emp is not None else baseline_cell_occ_a
            eff_active_fraction_b = eff_cell_occ_b
            eff_occ_obs_b = bool(obs_occ_emp is not None or cellular_occ_obs_s2)
            if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES:
                post_fixed_loaded_risc = {
                    m_k: rho_state * eff_cell_occ_b * float(pi_b_emp.get(m_k, 0.0))
                    for m_k in sorted(set(variant_weights) | set(pi_b_emp))
                }
            if post_ip_prov is not None:
                post_ip_prov["appliedCellularAgo2OccupancyFraction"] = round(eff_cell_occ_b, 6)
                post_ip_prov["cellularOccupancySource"] = (
                    "observed_post_perturbation_ago2_occupancy"
                    if obs_occ_emp is not None
                    else "external_baseline_ago2_calibration"
                )

        expressed_bg_genes = {g for g, v in baseline_tpm.items() if float(v) > 0}
        perturbed_coverage = _ec.classify_mirna_db_coverage(conn, perturbed_members, expressed_bg_genes)
        db_pred_union_count = max((int(v["db_target_count"]) for v in perturbed_coverage.values()), default=0)
        gene_ranks = {g: idx + 1 for idx, g in enumerate(sorted(baseline_tpm, key=lambda k: (-baseline_tpm[k], k)))}
        candidate_meta_by_gene: dict[str, dict[str, Any]] = {}
        for pm in perturbed_members:
            for cand in _ec.load_candidates(
                conn,
                pm,
                gene_ranks,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=user_site_aff_overrides,
            ):
                direct_target_genes.add(cand.gene_symbol)
                cand_wcs_val = float(cand.weighted_context_score) if cand.weighted_context_score is not None else 0.0
                cand_cs_val = float(cand.context_score) if cand.context_score is not None else cand_wcs_val
                if cand.gene_symbol not in candidate_meta_by_gene:
                    candidate_meta_by_gene[cand.gene_symbol] = {
                        "representative_transcript_id": cand.representative_transcript_id,
                        "site_type_summary": cand.site_type_summary,
                        "utr_span": cand.utr_span,
                        "mean_isoform_ratio": cand.mean_isoform_ratio,
                        "weighted_context_score": cand_wcs_val,
                        "context_score": cand_cs_val,
                    }
                else:
                    prev_mir = float(candidate_meta_by_gene[cand.gene_symbol].get("mean_isoform_ratio") or 0.0)
                    if float(cand.mean_isoform_ratio) > prev_mir:
                        candidate_meta_by_gene[cand.gene_symbol]["mean_isoform_ratio"] = cand.mean_isoform_ratio
                    prev_wcs = float(candidate_meta_by_gene[cand.gene_symbol].get("weighted_context_score") or 0.0)
                    if cand_wcs_val < prev_wcs:
                        candidate_meta_by_gene[cand.gene_symbol]["weighted_context_score"] = cand_wcs_val
                    prev_cs = float(candidate_meta_by_gene[cand.gene_symbol].get("context_score") or 0.0)
                    if cand_cs_val < prev_cs:
                        candidate_meta_by_gene[cand.gene_symbol]["context_score"] = cand_cs_val

        if db_pred_union_count == 0:
            db_target_coverage_status = "no_seed_family" if not families else "db_unindexed_family"
        elif any(int(v.get("expressed_target_count", 0)) > 0 for v in perturbed_coverage.values()):
            db_target_coverage_status = "predicted_with_expressed_targets"
        else:
            db_target_coverage_status = "predicted_targets_unexpressed"

        if db_pred_union_count == 0 and not direct_target_genes:
            target_coverage_status = "no_seed_family" if not families else "db_unindexed_family"
            extra_warnings.insert(
                0,
                f"DBカバレッジ注意 [{target_coverage_status}]: 指定された {canonical} は現在の参照DBの TargetScan 保存ファミリー予測テーブルに"
                "直接標的データが未収録であり、カスタム3'UTR配列からも直接結合部位は検出されませんでした"
                "（「生物学的に標的が存在しない/無変動である」こととは区別されます；AGO2枠の競合再配分のみ計算）。",
            )
        elif db_pred_union_count == 0 and direct_target_genes:
            target_coverage_status = "custom_fasta_direct_targets_adopted"
            extra_warnings.insert(
                0,
                f"カスタム3'UTR直接部位採用 [{target_coverage_status}]: {canonical} は参照DBの TargetScan 保存ファミリー予測テーブルには未収録ですが、"
                f"入力されたカスタム3'UTR配列から {len(direct_target_genes)} 遺伝子の直接結合部位を採用し、直接抑制とAGO2競合の双方を計算しました。",
            )
        elif not direct_target_genes:
            target_coverage_status = "predicted_targets_unexpressed"
            extra_warnings.insert(
                0,
                f"試料内標的未発現 [predicted_targets_unexpressed]: {canonical} には参照DB上に {db_pred_union_count} 件の予測標的が登録されていますが、"
                "本試料の基準RNA-seqで発現・保持されている直接標的部位がありません。",
            )
        else:
            target_coverage_status = "predicted_with_expressed_targets"

        apo_turn_s2 = float(ctx_s2.get("apo_ago2_turnover_ratio", DEFAULT_APO_AGO2_TURNOVER_RATIO))
        precomp_stab_mrna = (
            (
                _ec.build_mrna_profile_from_weights(baseline_tpm, eff_max_mrna, seed=int(state["randomSeed"]), include_molecule_stream=False)
                if baseline_tpm is not None
                else _ec.load_mrna_profile(conn, int(state["profileId"]), eff_max_mrna, seed=int(state["randomSeed"]), include_molecule_stream=False)
            )
            if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
            else None
        )
        init_f_free_a: dict[str, float] | None = (
            {
                str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                for mk, vk in per_guide_eq_a.items()
                if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
            }
            if isinstance(per_guide_eq_a, dict) and per_guide_eq_a
            else None
        )
        simulation = _ec.simulate_expression_profile(
            conn,
            profile_id=int(state["profileId"]),
            input_type=str(state["inputType"]),
            mirna_weights=variant_weights,
            matching_mode=eff_matching_mode,
            max_mirna_molecules=eff_max_mirna,
            max_mrna_molecules=eff_max_mrna,
            active_mirna_fraction=eff_active_fraction_b,
            observed_cellular_occupancy_measured=eff_occ_obs_b,
            repression_strength=repression_strength,
            repression_mode=repression_mode,
            rank_coupling_beta=rank_coupling_beta,
            ago2_pool_mode=ago2_pool_mode,
            seed=int(state["randomSeed"]),
            baseline_tpm=baseline_tpm,
            raw_mirna_weights=raw_base_weights,
            target_accessible_fractions=target_accessible_fractions,
            continuous_survival_formula=continuous_survival_formula,
            coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
            baseline_subpop_calibration_by_gene=baseline_subpop_cal_a,
            close_site_interaction_mode=close_site_interaction_mode,
            steric_exclusion_gap_nt=steric_exclusion_gap_nt,
            unindexed_guide_background_sink=unindexed_guide_bg_sink,
            unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
            base_mirna_weight_sum=base_mirna_weight_sum,
            site_overlap_mode=site_overlap_mode,
            fixed_loaded_risc_by_mirna=post_fixed_loaded_risc,
            post_binding_efficacy_mode=post_binding_efficacy_mode,
            masked_target_mirnas=masked_target_mirnas,
            masked_site_keys=masked_site_keys,
            physical_site_affinity_overrides=user_site_aff_overrides,
            include_coupled_snapshot=bool(phys_cfg["target_depletion"] and not point_prediction_only_s2),
            collect_adopted_site_details=bool(payload.get("collectAdoptedSiteDetails")),
            include_match_rows=False,
            point_prediction_only=bool(point_prediction_only_s2),
            skip_per_mirna_gene_maps=bool(point_prediction_only_s2 and not bool(bound_ago2_by_mirna_a)),
            skip_cf_sites=bool(
                point_prediction_only_s2
                and cf_equilibrium_mode in {"resolved_supply_intervention", "fixed_post_loading_virtual"}
                and eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
                and bool(per_guide_eq_a)
            ),
            cf_only_for_genes=(
                direct_target_genes
                if (
                    point_prediction_only_s2
                    and _ec.parse_bool_flag(payload.get("_skipSibOthChannels"), default=False)
                    and cf_equilibrium_mode == "fixed_endpoint_activities"
                )
                else None
            ),
            skip_isoform_bounds_and_alloc=bool(point_prediction_only_s2),
            apo_ago2_turnover_ratio=apo_turn_s2,
            cds_decoy_demand_fraction=cds_decoy_s2,
            nonconserved_seed_sponge_fraction=seed_sponge_s2,
            precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
            tissue_code=str(state.get("tissue") or "") or None,
            local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
            cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
            initial_f_free_by_guide=init_f_free_a,
        )
        coupled_snap_b: dict[str, Any] | None = simulation.pop("_coupled_solver_snapshot", None)

        # Partial-panel outside-mass bounds (`denominatorScope='targeted_partial_panel'` without `observedPanelLoadedShare`)
        if (
            post_loading_measured
            and bool(post_ip_res.get("outside_panel_mass_unknown"))
            and isinstance(post_ip_res.get("outside_panel_grid_compositions"), dict)
            and post_ip_prov is not None
        ):
            grid_comps_p: dict[float, dict[str, float]] = post_ip_res["outside_panel_grid_compositions"]
            obs_occ_p = post_ip_res.get("observed_cellular_occupancy")
            eff_occ_p = float(obs_occ_p) if obs_occ_p is not None else baseline_cell_occ_a
            panel_lfc_by_s: dict[float, dict[str, float]] = {}
            for s_p, comp_p in sorted(grid_comps_p.items()):
                w_p = {m_k: base_mirna_weight_sum * float(comp_p.get(m_k, 0.0)) for m_k in sorted(set(base_weights) | set(comp_p))}
                fix_p = (
                    {m_k: rho_state * eff_occ_p * float(comp_p.get(m_k, 0.0)) for m_k in w_p}
                    if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
                    else None
                )
                sim_p = _ec.simulate_expression_profile(
                    conn,
                    profile_id=int(state["profileId"]),
                    input_type=str(state["inputType"]),
                    mirna_weights=w_p,
                    matching_mode=eff_matching_mode,
                    max_mirna_molecules=eff_max_mirna,
                    max_mrna_molecules=eff_max_mrna,
                    active_mirna_fraction=eff_occ_p,
                    repression_strength=repression_strength,
                    repression_mode=repression_mode,
                    rank_coupling_beta=rank_coupling_beta,
                    ago2_pool_mode=ago2_pool_mode,
                    seed=int(state["randomSeed"]),
                    baseline_tpm=baseline_tpm,
                    raw_mirna_weights=raw_base_weights,
                    target_accessible_fractions=target_accessible_fractions,
                    continuous_survival_formula=continuous_survival_formula,
                    coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                    baseline_subpop_calibration_by_gene=baseline_subpop_cal_a,
                    close_site_interaction_mode=close_site_interaction_mode,
                    steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                    unindexed_guide_background_sink=unindexed_guide_bg_sink,
                    unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    base_mirna_weight_sum=base_mirna_weight_sum,
                    site_overlap_mode=site_overlap_mode,
                    fixed_loaded_risc_by_mirna=fix_p,
                    post_binding_efficacy_mode=post_binding_efficacy_mode,
                    masked_target_mirnas=masked_target_mirnas,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=user_site_aff_overrides,
                    include_match_rows=False,
                    point_prediction_only=True,
                    apo_ago2_turnover_ratio=apo_turn_s2,
                    cds_decoy_demand_fraction=cds_decoy_s2,
                    nonconserved_seed_sponge_fraction=seed_sponge_s2,
                    precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                    tissue_code=str(state.get("tissue") or "") or None,
                    local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                    cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                )
                s1_p, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_p["expression_rows"],
                    correction_r,
                    data_a,
                    matched_data_a=matched_data_a if matched_data_a else None,
                    corrected_virtual_mrna_a=corrected_virtual_mrna_a,
                    repression_data_a=repression_data_a if repression_data_a else None,
                )
                panel_lfc_by_s[s_p] = {
                    str(r_p["Gene_Symbol"]): (
                        float(r_p["log2_fold_change"])
                        if isinstance(r_p["log2_fold_change"], (int, float)) and math.isfinite(float(r_p["log2_fold_change"]))
                        else 0.0
                    )
                    for r_p in s1_p
                }
            dt_bounds_p: dict[str, dict[str, Any]] = {}
            for g_dt in sorted(direct_target_genes):
                vals_dt = [panel_lfc_by_s[sp].get(g_dt, 0.0) for sp in sorted(panel_lfc_by_s)]
                lo_dt, hi_dt = min(vals_dt), max(vals_dt)
                dt_bounds_p[g_dt] = {
                    "minLog2FC": round(lo_dt, 6),
                    "maxLog2FC": round(hi_dt, 6),
                    "directionRobust": bool((lo_dt > 1e-4 and hi_dt > 1e-4) or (lo_dt < -1e-4 and hi_dt < -1e-4)),
                }
            post_ip_prov["outsidePanelShareBounds"] = {
                "evaluatedPanelLoadedShares": sorted(panel_lfc_by_s.keys()),
                "evaluatedPanelShares": sorted(panel_lfc_by_s.keys()),
                "directTargetLog2fcBounds": dt_bounds_p,
            }

        # Evaluate locus-share prediction bounds across interior + boundary grid when shared arm contribution is unmeasured
        eval_shares_sorted: list[float] = []
        if (not point_prediction_only_s2) and isinstance(locus_diagnostics, dict) and locus_diagnostics.get("uncertaintySweepApplicable"):
            bounds_map = locus_diagnostics.get("sensitivityShareBoundsByArm") or {}
            first_bounds = next(iter(bounds_map.values()), None)
            if first_bounds and len(deleted_loci_info) == 1:
                sel_loc_id = str(deleted_loci_info[0]["locusId"])
                raw_grid_shares = first_bounds.get("evaluatedGridShares") or [
                    float(first_bounds["minDeletedShare"]),
                    0.5 * (float(first_bounds["minDeletedShare"]) + float(first_bounds["maxDeletedShare"])),
                    float(first_bounds["maxDeletedShare"]),
                ]
                eval_shares_sorted = sorted({round(float(x), 6) for x in raw_grid_shares})
                for g_idx, b_share in enumerate(eval_shares_sorted):
                    b_plan = _ec.resolve_perturbation_plan_and_weights(
                        conn,
                        raw_mirna=canonical,
                        preset=preset,
                        perturb_family=False,
                        raw_locus_id=sel_loc_id,
                        parsed_locus_share=float(b_share),
                        base_weights=base_weights,
                        raw_base_weights=raw_base_weights,
                        ago2_loading_mode=ago2_loading_mode,
                        perturbation_stage_override=raw_stage_override,
                    )
                    locus_bound_sims[f"grid_{g_idx}_{float(b_share):.6f}"] = _ec.simulate_expression_profile(
                        conn,
                        profile_id=int(state["profileId"]),
                        input_type=str(state["inputType"]),
                        mirna_weights=dict(b_plan["variant_weights"]),
                        matching_mode=eff_matching_mode,
                        max_mirna_molecules=eff_max_mirna,
                        max_mrna_molecules=eff_max_mrna,
                        active_mirna_fraction=active_fraction,
                        repression_strength=repression_strength,
                        repression_mode=repression_mode,
                        rank_coupling_beta=rank_coupling_beta,
                        ago2_pool_mode=ago2_pool_mode,
                        seed=int(state["randomSeed"]),
                        baseline_tpm=baseline_tpm,
                        raw_mirna_weights=raw_base_weights,
                        target_accessible_fractions=b_plan.get("target_accessible_fractions"),
                        continuous_survival_formula=continuous_survival_formula,
                        coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                        baseline_subpop_calibration_by_gene=baseline_subpop_cal_a,
                        close_site_interaction_mode=close_site_interaction_mode,
                        steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                        unindexed_guide_background_sink=unindexed_guide_bg_sink,
                        unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=utr_isoform_profiles,
                        site_isoform_ratios=site_isoform_ratios,
                        base_mirna_weight_sum=base_mirna_weight_sum,
                        site_overlap_mode=site_overlap_mode,
                        post_binding_efficacy_mode=post_binding_efficacy_mode,
                        masked_target_mirnas=masked_target_mirnas,
                        masked_site_keys=masked_site_keys,
                        physical_site_affinity_overrides=user_site_aff_overrides,
                        include_match_rows=False,
                        point_prediction_only=True,
                        observed_cellular_occupancy_measured=cellular_occ_obs_s2,
                        apo_ago2_turnover_ratio=apo_turn_s2,
                        cds_decoy_demand_fraction=cds_decoy_s2,
                        nonconserved_seed_sponge_fraction=seed_sponge_s2,
                        precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                        tissue_code=str(state.get("tissue") or "") or None,
                        local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                        cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                    )

        stage1_rows, _s1_1_5x, _s1_2_0x, _s1_map = _ec.apply_correction_for_data_b(
            simulation["expression_rows"],
            correction_r,
            data_a,
            matched_data_a=matched_data_a if matched_data_a else None,
            corrected_virtual_mrna_a=corrected_virtual_mrna_a,
            repression_data_a=repression_data_a if repression_data_a else None,
        )

        _skip_init_cf_eval = bool(
            cf_equilibrium_mode in {"resolved_supply_intervention", "fixed_post_loading_virtual"}
            and eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
            and bool(per_guide_eq_a)
            and bool(simulation.get("per_guide_equilibrium"))
        )
        (
            data_b_rows,
            changed_1_5x_rows,
            changed_2_0x_rows,
            data_b_map,
            validation_recommendations,
            tf_diagnostics,
        ) = _ec.enrich_perturbation_rows_and_recommendations(
            db_path,
            stage1_rows,
            baseline_tpm=baseline_tpm,
            data_a=data_a,
            correction_r=correction_r,
            matched_data_a=matched_data_a,
            direct_target_genes=direct_target_genes,
            direction_of_perturbation=direction,
            tf_cascade_eta=tf_cascade_eta,
            repression_strength=repression_strength,
            tf_control_mode=tf_cascade_control,
            repression_by_gene_mirna_a=repression_by_gene_mirna_a,
            repression_by_gene_mirna_b=simulation["repression_by_gene_mirna"],
            bound_ago2_by_mirna_a=bound_ago2_by_mirna_a,
            bound_ago2_by_mirna_b=simulation.get("bound_ago2_by_gene_mirna"),
            bound_ago2_total_a=bound_ago2_data_a,
            bound_ago2_total_b=simulation.get("bound_ago2_by_gene"),
            counterfactual_sites_a=(
                None
                if _skip_init_cf_eval
                else (counterfactual_sites_a if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES else None)
            ),
            counterfactual_sites_b=(
                None
                if _skip_init_cf_eval
                else (simulation.get("counterfactual_gene_state") if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES else None)
            ),
            utr_isoform_profiles=utr_isoform_profiles,
            baseline_subpop_calibration_by_gene=baseline_subpop_cal_a,
            continuous_survival_formula=continuous_survival_formula,
            site_overlap_mode=eff_ov_for_cf,
            steric_exclusion_gap_nt=eff_steric_gap_for_cf,
            close_site_interaction_mode=close_site_interaction_mode,
            perturbed_members_set=set(perturbed_members),
            sibling_family_set=set(family_members),
            candidate_meta_by_gene=candidate_meta_by_gene,
            masked_tf_drivers=masked_tf_drivers_pert,
            exclude_lineage_specific_edges=bool(payload.get("excludeLineageSpecificTfEdges", True)),
            conn=conn,
            fast_point_only=bool(
                point_prediction_only_s2
                and _ec.parse_bool_flag(payload.get("_skipSibOthChannels"), default=False)
            ),
        )

        existing_b_genes = {str(r["Gene_Symbol"]) for r in data_b_rows}
        closure_gamma_init = float(data_b_rows[0]["compositional_closure_gamma"]) if data_b_rows else 1.0
        for z_gene in sorted(set(state.get("baselineMeasuredZeroGenes") or state.get("baselineZeroGenes") or []) - existing_b_genes):
            cmeta_z = (candidate_meta_by_gene or {}).get(z_gene, {})
            data_b_rows.append(
                {
                    "Gene_Symbol": z_gene,
                    "dataA_tpm": 0.0,
                    "dataB_tpm": 0.0,
                    "direction": "unchanged",
                    "fold_change": 1.0,
                    "log2_fold_change": 0.0,
                    "compositional_tpm_log2fc": 0.0,
                    "compositional_closure_gamma": closure_gamma_init,
                    "mechanism_class": "unchanged",
                    "zero_effect_reason": "input_unmeasured_or_zero_baseline",
                    "response_layer": "unchanged",
                    "prediction_funnel_stage": "dropout_stage2_zero_virtual_mrna" if z_gene in direct_target_genes else "non_candidate_unchanged",
                    "gene_role": "mRNA_Target",
                    "baseline_saturation_pct": 0.0,
                    "repression_headroom_fold": 1.0,
                    "primary_ago2_log2fc": 0.0,
                    "perturbed_mirna_log2fc": 0.0,
                    "endogenous_displacement_log2fc": 0.0,
                    "sibling_family_log2fc": 0.0,
                    "other_mirnas_log2fc": 0.0,
                    "nonlinear_interaction_log2fc": 0.0,
                    "attribution_reconstruction_error_log2fc": 0.0,
                    "proportional_allocation_other_log2fc": 0.0,
                    "tf_cascade_log2fc": 0.0,
                    "delta_bound_ago2_perturbed": 0.0,
                    "delta_bound_ago2_sibling": 0.0,
                    "delta_bound_ago2_other": 0.0,
                    "delta_rep_perturbed_mirna": 0.0,
                    "delta_rep_sibling_family": 0.0,
                    "delta_rep_other_mirnas": 0.0,
                    "representative_transcript_id": str(cmeta_z.get("representative_transcript_id") or ""),
                    "target_site_types": str(cmeta_z.get("site_type_summary") or ""),
                    "correction_R": 1.0,
                    "matched_state_tpm_dataB": 0.0,
                    "matched_molecules_dataA": 0,
                    "matched_molecules_dataB": 0,
                    "virtual_count": 0,
                }
            )

        prediction_funnel, response_layer_summary = _ec.compute_prediction_funnel_and_layers(
            data_b_rows,
            direct_target_genes=direct_target_genes,
            repression_data_a=repression_data_a,
            repression_data_b=simulation["repression_sums_by_gene"],
            bound_ago2_data_a=bound_ago2_data_a,
            bound_ago2_data_b=simulation.get("bound_ago2_by_gene"),
            bound_ago2_by_mirna_a=bound_ago2_by_mirna_a,
            bound_ago2_by_mirna_b=simulation.get("bound_ago2_by_gene_mirna"),
        )

        # Populate multi-locus contribution sensitivity intervals across interior + boundary grid
        locus_robust_targets: list[dict[str, Any]] = []
        interior_sign_flip_count = 0
        if locus_bound_sims:
            bound_lfc_maps: dict[str, dict[str, float]] = {}
            ordered_grid_keys = list(locus_bound_sims.keys())
            for blabel in ordered_grid_keys:
                bsim = locus_bound_sims[blabel]
                b_s1, _, _, _ = _ec.apply_correction_for_data_b(
                    bsim["expression_rows"],
                    correction_r,
                    data_a,
                    matched_data_a=matched_data_a if matched_data_a else None,
                    corrected_virtual_mrna_a=corrected_virtual_mrna_a,
                    repression_data_a=repression_data_a if repression_data_a else None,
                )
                b_rows, _, _, _, _, _ = _ec.enrich_perturbation_rows_and_recommendations(
                    db_path,
                    b_s1,
                    baseline_tpm=baseline_tpm,
                    data_a=data_a,
                    correction_r=correction_r,
                    matched_data_a=matched_data_a,
                    direct_target_genes=direct_target_genes,
                    direction_of_perturbation=direction,
                    tf_cascade_eta=tf_cascade_eta,
                    repression_strength=repression_strength,
                    tf_control_mode=tf_cascade_control,
                    repression_by_gene_mirna_a=repression_by_gene_mirna_a,
                    repression_by_gene_mirna_b=bsim["repression_by_gene_mirna"],
                    bound_ago2_by_mirna_a=bound_ago2_by_mirna_a,
                    bound_ago2_by_mirna_b=bsim.get("bound_ago2_by_gene_mirna"),
                    bound_ago2_total_a=bound_ago2_data_a,
                    bound_ago2_total_b=bsim.get("bound_ago2_by_gene"),
                    counterfactual_sites_a=counterfactual_sites_a if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES else None,
                    counterfactual_sites_b=bsim.get("counterfactual_gene_state") if eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES else None,
                    utr_isoform_profiles=utr_isoform_profiles,
                    baseline_subpop_calibration_by_gene=baseline_subpop_cal_a,
                    continuous_survival_formula=continuous_survival_formula,
                    site_overlap_mode=eff_ov_for_cf,
                    steric_exclusion_gap_nt=eff_steric_gap_for_cf,
                    close_site_interaction_mode=close_site_interaction_mode,
                    perturbed_members_set=set(perturbed_members),
                    sibling_family_set=set(family_members),
                    candidate_meta_by_gene=candidate_meta_by_gene,
                    masked_tf_drivers=masked_tf_drivers_pert,
                    conn=conn,
                )
                bound_lfc_maps[blabel] = {
                    str(r["Gene_Symbol"]): (
                        float(r["log2_fold_change"])
                        if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
                        else 0.0
                    )
                    for r in b_rows
                }
            grid_range_pair = (
                [round(eval_shares_sorted[0], 6), round(eval_shares_sorted[-1], 6)]
                if eval_shares_sorted
                else None
            )
            grid_shares_str = ";".join(f"{x:.6f}" for x in eval_shares_sorted)
            grid_pts_cnt = len(ordered_grid_keys)
            for row in data_b_rows:
                g = str(row["Gene_Symbol"])
                mid_lfc = (
                    float(row["log2_fold_change"])
                    if isinstance(row["log2_fold_change"], (int, float)) and math.isfinite(float(row["log2_fold_change"]))
                    else 0.0
                )
                grid_vals = [bound_lfc_maps[k].get(g, mid_lfc) for k in ordered_grid_keys]
                min_lfc = min(grid_vals)
                max_lfc = max(grid_vals)
                has_pos = any(v > 1e-4 for v in grid_vals)
                has_neg = any(v < -1e-4 for v in grid_vals)
                sign_flip = bool(has_pos and has_neg)
                if sign_flip and g in direct_target_genes:
                    interior_sign_flip_count += 1
                dir_rob = bool((min_lfc > 1e-4 and max_lfc > 1e-4) or (min_lfc < -1e-4 and max_lfc < -1e-4))
                row["locus_share_min_log2fc"] = round(min_lfc, 6)
                row["locus_share_max_log2fc"] = round(max_lfc, 6)
                row["locus_direction_robust"] = dir_rob
                row["locus_interior_sign_flip"] = sign_flip
                row["locus_evaluated_grid_range"] = (
                    f"[{grid_range_pair[0]:.6f}, {grid_range_pair[1]:.6f}]" if grid_range_pair else ""
                )
                row["locus_evaluated_grid_shares"] = grid_shares_str
                row["locus_evaluated_grid_points"] = grid_pts_cnt
                if dir_rob and g in direct_target_genes:
                    locus_robust_targets.append(
                        {
                            "Gene_Symbol": g,
                            "pointLog2FC": round(mid_lfc, 4),
                            "minLog2FC": round(min_lfc, 4),
                            "maxLog2FC": round(max_lfc, 4),
                            "evaluatedGridRange": grid_range_pair,
                            "evaluatedGridShares": eval_shares_sorted,
                            "evaluatedGridPointCount": grid_pts_cnt,
                        }
                    )
            locus_robust_targets.sort(key=lambda item: (-abs(float(item["pointLog2FC"])), item["Gene_Symbol"]))
            if isinstance(locus_diagnostics, dict):
                locus_diagnostics = {
                    **locus_diagnostics,
                    "evaluatedGridCount": grid_pts_cnt,
                    "evaluatedGridPointCount": grid_pts_cnt,
                    "evaluatedGridRange": grid_range_pair,
                    "evaluatedGridShares": eval_shares_sorted,
                    "locusDirectionRobustDirectTargetCount": len(locus_robust_targets),
                    "interiorSignFlipDirectTargetCount": interior_sign_flip_count,
                    "topLocusDirectionRobustTargets": locus_robust_targets[:20],
                }
        else:
            for row in data_b_rows:
                mid_lfc = (
                    float(row["log2_fold_change"])
                    if isinstance(row["log2_fold_change"], (int, float)) and math.isfinite(float(row["log2_fold_change"]))
                    else 0.0
                )
                row["locus_share_min_log2fc"] = round(mid_lfc, 6)
                row["locus_share_max_log2fc"] = round(mid_lfc, 6)
                row["locus_direction_robust"] = abs(mid_lfc) > 1e-4
                row["locus_interior_sign_flip"] = False
                row["locus_evaluated_grid_range"] = "deterministic_1_point"
                row["locus_evaluated_grid_shares"] = "deterministic_1_point"
                row["locus_evaluated_grid_points"] = 1

        # Optional supply-intervention equilibrium re-solve for counterfactual attribution (`resolved_supply_intervention`)
        # or explicit post-loading virtual mode (`fixed_post_loading_virtual`)
        per_guide_eq_b_init: dict[str, dict[str, float]] = simulation.get("per_guide_equilibrium") or {}
        counterfactual_equilibrium_summary: dict[str, Any] = {
            "counterfactualEquilibriumMode": cf_equilibrium_mode,
            "equilibriumResolvedChannels": False,
            "interventionStageByChannel": {
                "perturbed": "fixed_free_guide_concentration",
                "endogenous_displacement": "fixed_free_guide_concentration",
                "sibling": "fixed_free_guide_concentration",
                "other": "fixed_free_guide_concentration",
                "perturbed_mirna_log2fc": "fixed_free_guide_concentration",
                "endogenous_displacement_log2fc": "fixed_free_guide_concentration",
                "sibling_family_log2fc": "fixed_free_guide_concentration",
                "other_mirnas_log2fc": "fixed_free_guide_concentration",
            },
        }
        recomputed_cf_channels = False
        if (
            cf_equilibrium_mode in {"resolved_supply_intervention", "fixed_post_loading_virtual"}
            and eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
            and per_guide_eq_a
            and per_guide_eq_b_init
        ):
            pert_set_cf = set(perturbed_members)
            sib_set_cf = set(family_members) - pert_set_cf
            all_eq_m = sorted(set(per_guide_eq_a) | set(per_guide_eq_b_init) | set(base_weights) | set(variant_weights))
            inert_comp_id = "__inert_ago2_competitor__"
            base_masked_set = set(masked_target_mirnas or ())
            skip_sib_oth_channels_s2 = _ec.parse_bool_flag(payload.get("_skipSibOthChannels"), default=False)
            init_f_free_b: dict[str, float] | None = (
                {
                    str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                    for mk, vk in per_guide_eq_b_init.items()
                    if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
                }
                if isinstance(per_guide_eq_b_init, dict) and per_guide_eq_b_init
                else init_f_free_a
            )

            def _run_cf_sim(
                w_cf: dict[str, float],
                *,
                acc_cf: dict[str, float] | None = None,
                fix_cf: dict[str, float] | None = None,
                extra_mask: set[str] | None = None,
                act_frac_cf: float = active_fraction,
                obs_occ_cf: bool = cellular_occ_obs_s2,
                is_base_cf: bool = False,
                base_cal_cf: dict[str, dict[str, Any]] | None = baseline_subpop_cal_a,
                warm_f_free: dict[str, float] | None = init_f_free_a,
            ) -> tuple[dict[str, Any], float]:
                m_mask = (base_masked_set | extra_mask) if extra_mask else (base_masked_set if base_masked_set else None)
                sim_c = _ec.simulate_expression_profile(
                    conn,
                    profile_id=int(state["profileId"]),
                    input_type=str(state["inputType"]),
                    mirna_weights=w_cf,
                    matching_mode=eff_matching_mode,
                    max_mirna_molecules=eff_max_mirna,
                    max_mrna_molecules=eff_max_mrna,
                    active_mirna_fraction=act_frac_cf,
                    observed_cellular_occupancy_measured=obs_occ_cf,
                    repression_strength=repression_strength,
                    repression_mode=repression_mode,
                    rank_coupling_beta=rank_coupling_beta,
                    ago2_pool_mode=ago2_pool_mode,
                    seed=int(state["randomSeed"]),
                    baseline_tpm=baseline_tpm,
                    raw_mirna_weights=raw_base_weights,
                    target_accessible_fractions=acc_cf,
                    fixed_loaded_risc_by_mirna=fix_cf,
                    continuous_survival_formula=continuous_survival_formula,
                    coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                    is_baseline_state=is_base_cf,
                    baseline_subpop_calibration_by_gene=(None if is_base_cf else base_cal_cf),
                    close_site_interaction_mode=close_site_interaction_mode,
                    steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                    unindexed_guide_background_sink=unindexed_guide_bg_sink,
                    unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    base_mirna_weight_sum=base_mirna_weight_sum,
                    site_overlap_mode=site_overlap_mode,
                    post_binding_efficacy_mode=post_binding_efficacy_mode,
                    masked_target_mirnas=m_mask,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=user_site_aff_overrides,
                    include_match_rows=False,
                    point_prediction_only=True,
                    skip_cf_sites=True,
                    skip_isoform_bounds_and_alloc=True,
                    skip_per_mirna_gene_maps=True,
                    apo_ago2_turnover_ratio=apo_turn_s2,
                    cds_decoy_demand_fraction=cds_decoy_s2,
                    nonconserved_seed_sponge_fraction=seed_sponge_s2,
                    precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                    tissue_code=str(state.get("tissue") or "") or None,
                    local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                    cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                    initial_f_free_by_guide=warm_f_free,
                )
                ld_c = float(sim_c["matching_diagnostics"].get("loadedAgo2PerMrna", 0.0))
                occ_c = (ld_c / rho_state) if rho_state > 0.0 else 0.0
                return sim_c, occ_c

            def _lfc_vs_ref(sim_num: dict[str, Any], corr_ref: dict[str, float], da_ref: dict[str, float], sim_ref: dict[str, Any]) -> dict[str, float]:
                rows_n, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_num["expression_rows"],
                    corr_ref,
                    da_ref,
                    matched_data_a=sim_ref["matched_counts_by_gene"],
                    corrected_virtual_mrna_a=float(sim_ref["summary"]["correctedVirtualMrnaMolecules"]),
                    repression_data_a=sim_ref["repression_sums_by_gene"],
                )
                return {
                    str(rc["Gene_Symbol"]): (
                        float(rc["log2_fold_change"])
                        if isinstance(rc["log2_fold_change"], (int, float)) and math.isfinite(float(rc["log2_fold_change"]))
                        else 0.0
                    )
                    for rc in rows_n
                }

            if cf_equilibrium_mode == "resolved_supply_intervention":
                # Place intervention strictly on PRE-LOADING guide supply and reload ALL guides competitively under common
                # cellular AGO2 capacity `rho_state` (`cellularAgo2Occupancy <= 1.0` strictly on every counterfactual state!).
                f_eff_cf = _ec._effective_continuous_ago2_occupancy(
                    active_fraction, measured=cellular_occ_obs_s2,
                )
                tau_cf = max(1.0, float(payload.get("apoAgo2TurnoverRatio") or state.get("apoAgo2TurnoverRatio") or DEFAULT_APO_AGO2_TURNOVER_RATIO))
                k_load_cf = tau_cf * base_mirna_weight_sum * max(1e-6, 1.0 - f_eff_cf) / f_eff_cf
                use_load_comp_cf = bool(phys_cfg["loading_competition"])
                u_a_cf = {m: max(0.0, float(base_weights.get(m, 0.0))) for m in all_eq_m}
                fixed_bbb_boundary = None
                if post_fixed_loaded_risc is not None:
                    observed_occupancy = math.fsum(post_fixed_loaded_risc.values()) / rho_state
                    # The inverse at exact saturation is infinite. Keep that measured endpoint fixed,
                    # and use the finite near-saturation supply as a limiting intervention.
                    inverse_occupancy = min(1.0 - 1e-9, observed_occupancy)
                    scale = (
                        k_load_cf / (1.0 - inverse_occupancy)
                        if use_load_comp_cf
                        else base_mirna_weight_sum / f_eff_cf
                    )
                    u_b_cf = {m: scale * post_fixed_loaded_risc.get(m, 0.0) / rho_state for m in all_eq_m}
                    if not use_load_comp_cf or observed_occupancy >= 1.0 - 1e-9:
                        fixed_bbb_boundary = post_fixed_loaded_risc
                    same_loaded_guides = all(
                        abs(post_fixed_loaded_risc.get(m, 0.0) - per_guide_eq_a.get(m, {}).get("loadedAgo2PerMrna", 0.0)) <= 1e-12
                        for m in all_eq_m
                    )
                    if same_loaded_guides:
                        u_b_cf = dict(u_a_cf)
                        fixed_bbb_boundary = post_fixed_loaded_risc
                else:
                    u_b_cf = {m: max(0.0, float(variant_weights.get(m, 0.0))) for m in all_eq_m}

                def _cap_fixed_if_no_load_comp(w_in: dict[str, float]) -> dict[str, float] | None:
                    if use_load_comp_cf:
                        return None
                    raw_f = {
                        m_k: (rho_state * f_eff_cf) * (max(0.0, float(v_k)) / max(1e-12, base_mirna_weight_sum))
                        for m_k, v_k in w_in.items()
                        if float(v_k) > 0.0
                    }
                    tot_f = math.fsum(raw_f.values())
                    if tot_f > rho_state and tot_f > 0.0:
                        sc = rho_state / tot_f
                        return {m_k: v_f * sc for m_k, v_f in raw_f.items()}
                    return None

                acc_b_cf = target_accessible_fractions
                acc_baa = {m_c: float(acc_b_cf[m_c]) for m_c in pert_set_cf if acc_b_cf and m_c in acc_b_cf} or None
                acc_aba = {m_c: float(acc_b_cf[m_c]) for m_c in sib_set_cf if acc_b_cf and m_c in acc_b_cf} or None
                acc_aab = {
                    m_c: float(acc_b_cf[m_c])
                    for m_c in all_eq_m
                    if m_c not in pert_set_cf and m_c not in sib_set_cf and acc_b_cf and m_c in acc_b_cf
                } or None

                # Reuse already-solved baseline `(AAA)` and post-perturbation `(BBB)` without redundant full solves (`P2-2`)!
                fix_aaa_cf = (
                    {m: rho_state * u_a_cf[m] / base_mirna_weight_sum for m in all_eq_m}
                    if cellular_occ_obs_s2 and active_fraction == 1.0
                    else _cap_fixed_if_no_load_comp(u_a_cf)
                )
                fix_bbb_cf = fixed_bbb_boundary if fixed_bbb_boundary is not None else _cap_fixed_if_no_load_comp(u_b_cf)
                can_reuse_state_a_cf = bool(
                    fix_aaa_cf is None
                    and bool(matched_data_a)
                    and bool(repression_data_a)
                    and (
                        continuous_survival_formula != "coupled_steady_state_kinetic"
                        or coupled_kinetic_calibration_mode != "baseline_calibrated"
                        or baseline_subpop_cal_a is not None
                    )
                )
                can_reuse_state_ab_cf = bool(
                    can_reuse_state_a_cf
                    and (
                        (
                            post_fixed_loaded_risc is None
                            and not post_loading_measured
                            and fix_bbb_cf is None
                            and eff_active_fraction_b == active_fraction
                            and eff_occ_obs_b == cellular_occ_obs_s2
                        )
                        or (post_fixed_loaded_risc is not None and post_loading_measured)
                    )
                )
                if can_reuse_state_ab_cf:
                    cal_aaa = baseline_subpop_cal_a
                    corr_aaa = correction_r
                    data_a_aaa = data_a
                    sim_aaa = {
                        "matched_counts_by_gene": matched_data_a,
                        "repression_sums_by_gene": repression_data_a,
                        "summary": {"correctedVirtualMrnaMolecules": corrected_virtual_mrna_a},
                        "per_guide_equilibrium": per_guide_eq_a,
                    }
                    occ_aaa = (
                        math.fsum(float((per_guide_eq_a.get(m_c) or {}).get("loadedAgo2PerMrna", 0.0)) for m_c in all_eq_m)
                        / rho_state
                        if rho_state > 0.0
                        else 0.0
                    )
                    sim_bbb = simulation
                    occ_bbb = (
                        float(simulation["matching_diagnostics"].get("loadedAgo2PerMrna", 0.0)) / rho_state
                        if rho_state > 0.0
                        else 0.0
                    )
                    lfc_bbb_map = {
                        str(rc_s1["Gene_Symbol"]): (
                            float(rc_s1["log2_fold_change"])
                            if isinstance(rc_s1["log2_fold_change"], (int, float)) and math.isfinite(float(rc_s1["log2_fold_change"]))
                            else 0.0
                        )
                        for rc_s1 in stage1_rows
                    }
                    eq_aaa_cf = per_guide_eq_a
                    eq_bbb_cf = per_guide_eq_b_init
                elif can_reuse_state_a_cf:
                    cal_aaa = baseline_subpop_cal_a
                    corr_aaa = correction_r
                    data_a_aaa = data_a
                    sim_aaa = {
                        "matched_counts_by_gene": matched_data_a,
                        "repression_sums_by_gene": repression_data_a,
                        "summary": {"correctedVirtualMrnaMolecules": corrected_virtual_mrna_a},
                        "per_guide_equilibrium": per_guide_eq_a,
                    }
                    occ_aaa = (
                        math.fsum(float((per_guide_eq_a.get(m_c) or {}).get("loadedAgo2PerMrna", 0.0)) for m_c in all_eq_m)
                        / rho_state
                        if rho_state > 0.0
                        else 0.0
                    )
                    sim_bbb, occ_bbb = _run_cf_sim(
                        u_b_cf,
                        acc_cf=acc_b_cf,
                        fix_cf=fix_bbb_cf,
                        base_cal_cf=cal_aaa,
                        warm_f_free=init_f_free_b,
                    )
                    lfc_bbb_map = _lfc_vs_ref(sim_bbb, corr_aaa, data_a_aaa, sim_aaa)
                    eq_aaa_cf = per_guide_eq_a
                    eq_bbb_cf = sim_bbb.get("per_guide_equilibrium") or {}
                else:
                    sim_aaa, occ_aaa = _run_cf_sim(
                        u_a_cf,
                        acc_cf=None,
                        fix_cf=fix_aaa_cf,
                        is_base_cf=True,
                        warm_f_free=init_f_free_a,
                    )
                    cal_aaa = sim_aaa.get("baseline_subpop_calibration_by_gene")
                    _da_aaa, corr_aaa, data_a_aaa, _ = _ec.compute_correction_and_data_a(sim_aaa["expression_rows"])
                    sim_bbb, occ_bbb = _run_cf_sim(
                        u_b_cf,
                        acc_cf=acc_b_cf,
                        fix_cf=fix_bbb_cf,
                        base_cal_cf=cal_aaa,
                        warm_f_free=init_f_free_b,
                    )
                    lfc_bbb_map = _lfc_vs_ref(sim_bbb, corr_aaa, data_a_aaa, sim_aaa)
                    eq_aaa_cf = sim_aaa.get("per_guide_equilibrium") or {}
                    eq_bbb_cf = sim_bbb.get("per_guide_equilibrium") or {}
                loaded_a_cf = {
                    m_c: float((eq_aaa_cf.get(m_c) or {}).get("loadedAgo2PerMrna", 0.0))
                    for m_c in all_eq_m
                }
                loaded_b_cf = {
                    m_c: float((eq_bbb_cf.get(m_c) or {}).get("loadedAgo2PerMrna", 0.0))
                    for m_c in all_eq_m
                }

                endpoint_loading_error = max(
                    abs(expected.get(m, {}).get("loadedAgo2PerMrna", 0.0) - reconstructed.get(m, 0.0))
                    for expected, reconstructed in ((per_guide_eq_a, loaded_a_cf), (per_guide_eq_b_init, loaded_b_cf))
                    for m in all_eq_m
                )
                supply_identified = not (
                    post_fixed_loaded_risc is not None
                    and use_load_comp_cf
                    and not same_loaded_guides
                    and (observed_occupancy >= 1.0 - 1e-9 or occ_aaa >= 1.0 - 1e-9)
                )

                sib_supply_changed = any(
                    abs(u_b_cf.get(m_c, 0.0) - u_a_cf.get(m_c, 0.0)) > 1e-12
                    or (acc_aba is not None and abs(float(acc_aba.get(m_c, 1.0)) - 1.0) > 1e-12)
                    for m_c in sib_set_cf
                )
                oth_set_cf = set(all_eq_m) - pert_set_cf - sib_set_cf
                oth_supply_changed = any(
                    abs(u_b_cf.get(m_c, 0.0) - u_a_cf.get(m_c, 0.0)) > 1e-12
                    or (acc_aab is not None and abs(float(acc_aab.get(m_c, 1.0)) - 1.0) > 1e-12)
                    for m_c in oth_set_cf
                )

                w_baa_sup = {m_c: (u_b_cf.get(m_c, 0.0) if m_c in pert_set_cf else u_a_cf.get(m_c, 0.0)) for m_c in all_eq_m}
                if not sib_supply_changed and not oth_supply_changed:
                    sim_baa_sup, occ_baa_sup, lfc_baa_sup_map = sim_bbb, occ_bbb, lfc_bbb_map
                else:
                    warm_baa_cf = (
                        {
                            m_c: (
                                (init_f_free_b or {}).get(m_c, 0.0)
                                if m_c in pert_set_cf
                                else (init_f_free_a or {}).get(m_c, 0.0)
                            )
                            for m_c in all_eq_m
                        }
                        if (init_f_free_a or init_f_free_b)
                        else init_f_free_a
                    )
                    sim_baa_sup, occ_baa_sup = _run_cf_sim(
                        w_baa_sup,
                        acc_cf=acc_baa,
                        fix_cf=_cap_fixed_if_no_load_comp(w_baa_sup),
                        base_cal_cf=cal_aaa,
                        warm_f_free=warm_baa_cf,
                    )
                    lfc_baa_sup_map = _lfc_vs_ref(sim_baa_sup, corr_aaa, data_a_aaa, sim_aaa)

                sum_up_a = math.fsum(u_a_cf.get(m_c, 0.0) for m_c in pert_set_cf)
                sum_up_b = math.fsum(u_b_cf.get(m_c, 0.0) for m_c in pert_set_cf)
                delta_up = sum_up_b - sum_up_a
                occ_interm = occ_aaa
                pert_order_label = "supply_hold_direct"
                if delta_up > 1e-12:
                    # Inert pre-loading competitor holds exact AGO2 loading displacement (`<= 100%` capacity) without direct MRE binding.
                    # Memoize on `_inMemoryState` when shared-Mock perturbations apply identical `delta_up` (`0.0` ULP).
                    _in_mem_st_cf = payload.get("_inMemoryState")
                    _inert_disp_cache = (
                        _in_mem_st_cf.setdefault("_cachedInertDispByKey", {})
                        if (
                            isinstance(_in_mem_st_cf, dict)
                            and can_reuse_state_ab_cf
                            and not user_site_aff_overrides
                            and not masked_site_keys
                        )
                        else None
                    )
                    _inert_disp_key = (
                        round(float(delta_up), 12),
                        str(eff_matching_mode),
                        str(continuous_survival_formula),
                        str(coupled_kinetic_calibration_mode),
                        str(close_site_interaction_mode),
                        int(steric_exclusion_gap_nt),
                        round(float(active_fraction), 8),
                        round(float(apo_turn_s2), 8),
                        round(float(cds_decoy_s2), 8),
                        round(float(seed_sponge_s2), 8),
                        str(post_binding_efficacy_mode),
                        str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                        str(state.get("tissue") or ""),
                        tuple(sorted(base_masked_set)),
                    )
                    if _inert_disp_cache is not None and _inert_disp_key in _inert_disp_cache:
                        lfc_p_disp_map, occ_interm = _inert_disp_cache[_inert_disp_key]
                    else:
                        w_m_disp = dict(u_a_cf)
                        w_m_disp[inert_comp_id] = delta_up
                        sim_m, occ_interm = _run_cf_sim(
                            w_m_disp,
                            acc_cf=None,
                            fix_cf=_cap_fixed_if_no_load_comp(w_m_disp),
                            extra_mask={inert_comp_id},
                            base_cal_cf=cal_aaa,
                            warm_f_free=(init_f_free_b or init_f_free_a),
                        )
                        lfc_p_disp_map = _lfc_vs_ref(sim_m, corr_aaa, data_a_aaa, sim_aaa)
                        if _inert_disp_cache is not None:
                            _inert_disp_cache[_inert_disp_key] = (lfc_p_disp_map, occ_interm)
                    lfc_p_direct_map = {
                        g_k: lfc_baa_sup_map.get(g_k, 0.0) - lfc_p_disp_map.get(g_k, 0.0)
                        for g_k in baseline_tpm
                    }
                    pert_order_label = "inert_competitor_displacement_split"
                elif delta_up < -1e-12:
                    # Inert slot-holder retains vacated AGO2 slots (`<= 100%` capacity) to isolate direct MRE derepression before redistribution
                    w_m_hold = dict(w_baa_sup)
                    w_m_hold[inert_comp_id] = -delta_up
                    sim_m, occ_interm = _run_cf_sim(
                        w_m_hold,
                        acc_cf=acc_baa,
                        fix_cf=_cap_fixed_if_no_load_comp(w_m_hold),
                        extra_mask={inert_comp_id},
                        base_cal_cf=cal_aaa,
                    )
                    lfc_p_direct_map = _lfc_vs_ref(sim_m, corr_aaa, data_a_aaa, sim_aaa)
                    lfc_p_disp_map = {
                        g_k: lfc_baa_sup_map.get(g_k, 0.0) - lfc_p_direct_map.get(g_k, 0.0)
                        for g_k in baseline_tpm
                    }
                    pert_order_label = "inert_slotholder_redistribution_split"
                else:
                    lfc_p_direct_map = dict(lfc_baa_sup_map)
                    lfc_p_disp_map = {g_k: 0.0 for g_k in baseline_tpm}

                def _eval_capacity_feasible_channel(
                    ch_set: set[str],
                    ch_acc: dict[str, float] | None,
                ) -> tuple[dict[str, float], float, str, bool]:
                    """Evaluate isolated channel effect under `<= 100%` AGO2 capacity so any non-binding channel gets `0.0` (Item 5)."""
                    if not ch_set:
                        return {}, occ_aaa, "empty_channel", False
                    ch_changed = any(
                        abs(loaded_b_cf.get(m_c, 0.0) - loaded_a_cf.get(m_c, 0.0)) > 1e-13
                        or (ch_acc is not None and abs(float(ch_acc.get(m_c, 1.0)) - 1.0) > 1e-12)
                        for m_c in ch_set
                    )
                    if not ch_changed:
                        return {}, occ_aaa, "unchanged", False
                    delta_ld_ch = math.fsum(
                        loaded_b_cf.get(m_c, 0.0) - loaded_a_cf.get(m_c, 0.0)
                        for m_c in ch_set
                    )
                    if delta_ld_ch <= 1e-14:
                        # Forward switch from `AAA`: total loaded AGO2 `= sum(L^A) + delta_ld_ch <= sum(L^A) <= rho_state`
                        fix_only_ch = {
                            m_c: (loaded_b_cf.get(m_c, 0.0) if m_c in ch_set else loaded_a_cf.get(m_c, 0.0))
                            for m_c in all_eq_m
                        }
                        warm_only_ch = (
                            {
                                m_c: (
                                    (init_f_free_b or {}).get(m_c, 0.0)
                                    if m_c in ch_set
                                    else (init_f_free_a or {}).get(m_c, 0.0)
                                )
                                for m_c in all_eq_m
                            }
                            if (init_f_free_a or init_f_free_b)
                            else init_f_free_a
                        )
                        sim_ch, occ_ch = _run_cf_sim(
                            base_weights,
                            acc_cf=ch_acc,
                            fix_cf=fix_only_ch,
                            base_cal_cf=cal_aaa,
                            warm_f_free=warm_only_ch,
                        )
                        return _lfc_vs_ref(sim_ch, corr_aaa, data_a_aaa, sim_aaa), occ_ch, "forward_from_AAA", True
                    # Backward switch from `BBB`: total loaded AGO2 `= sum(L^B) - delta_ld_ch < sum(L^B) <= rho_state`
                    fix_no_ch = {
                        m_c: (loaded_a_cf.get(m_c, 0.0) if m_c in ch_set else loaded_b_cf.get(m_c, 0.0))
                        for m_c in all_eq_m
                    }
                    acc_no_ch = {
                        m_c: float(acc_b_cf[m_c])
                        for m_c in all_eq_m
                        if m_c not in ch_set and acc_b_cf and m_c in acc_b_cf
                    } or None
                    sim_no_ch, occ_ch = _run_cf_sim(
                        variant_weights,
                        acc_cf=acc_no_ch,
                        fix_cf=fix_no_ch,
                        base_cal_cf=cal_aaa,
                        warm_f_free=init_f_free_b,
                    )
                    lfc_no_ch = _lfc_vs_ref(sim_no_ch, corr_aaa, data_a_aaa, sim_aaa)
                    return (
                        {g_k: lfc_bbb_map.get(g_k, 0.0) - lfc_no_ch.get(g_k, 0.0) for g_k in baseline_tpm},
                        occ_ch,
                        "backward_from_BBB",
                        True,
                    )

                if skip_sib_oth_channels_s2 and not sib_supply_changed and not oth_supply_changed:
                    lfc_aba_sup_map, occ_aba_sup, sib_order_label, sib_re_solved = {}, occ_aaa, "skipped_point_benchmark", False
                    lfc_aab_sup_map, occ_aab_sup, oth_order_label, oth_re_solved = (
                        dict(lfc_p_disp_map),
                        occ_interm,
                        "displacement_assigned_point_benchmark",
                        False,
                    )
                else:
                    lfc_aba_sup_map, occ_aba_sup, sib_order_label, sib_re_solved = _eval_capacity_feasible_channel(
                        sib_set_cf, acc_aba
                    )
                    lfc_aab_sup_map, occ_aab_sup, oth_order_label, oth_re_solved = _eval_capacity_feasible_channel(
                        oth_set_cf, acc_aab
                    )

                stage1_lfc_map = {
                    str(r_s1["Gene_Symbol"]): float(r_s1["log2_fold_change"])
                    for r_s1 in stage1_rows
                    if isinstance(r_s1.get("log2_fold_change"), (int, float))
                    and math.isfinite(float(r_s1["log2_fold_change"]))
                }
                max_recon_err = 0.0
                for row_cf in data_b_rows:
                    if float(row_cf.get("dataA_tpm", 0.0)) <= 0.0:
                        continue
                    g_cf = str(row_cf["Gene_Symbol"])
                    p_lfc_cf = stage1_lfc_map.get(g_cf, float(row_cf.get("primary_ago2_log2fc", 0.0) or 0.0))
                    lfc_bbb_g = float(lfc_bbb_map.get(g_cf, 0.0))
                    disp_g = float(lfc_p_disp_map.get(g_cf, 0.0))
                    pert_eq = float(lfc_p_direct_map.get(g_cf, 0.0))
                    sib_eq = float(lfc_aba_sup_map.get(g_cf, 0.0))
                    oth_eq = float(lfc_aab_sup_map.get(g_cf, 0.0))
                    nonlin_eq = lfc_bbb_g - (pert_eq + sib_eq + oth_eq)
                    recon_err_eq = p_lfc_cf - lfc_bbb_g
                    if abs(pert_eq) <= 1e-13:
                        pert_eq = 0.0
                    if abs(disp_g) <= 1e-13:
                        disp_g = 0.0
                    if abs(sib_eq) <= 1e-13:
                        sib_eq = 0.0
                    if abs(oth_eq) <= 1e-13:
                        oth_eq = 0.0
                    if abs(nonlin_eq) <= 1e-13:
                        nonlin_eq = 0.0
                    if abs(recon_err_eq) > max_recon_err:
                        max_recon_err = abs(recon_err_eq)
                    row_cf["perturbed_mirna_log2fc"] = round(pert_eq, 6)
                    row_cf["endogenous_displacement_log2fc"] = round(disp_g, 6)
                    row_cf["sibling_family_log2fc"] = round(sib_eq, 6)
                    row_cf["other_mirnas_log2fc"] = round(oth_eq, 6)
                    row_cf["nonlinear_interaction_log2fc"] = round(nonlin_eq, 6)
                    row_cf["attribution_reconstruction_error_log2fc"] = round(recon_err_eq, 8)

                all_occs = {
                    "AAA": round(occ_aaa, 6),
                    "BAA_supply": round(occ_baa_sup, 6),
                    "loading_interm": round(occ_interm, 6),
                    "ABA_supply": round(occ_aba_sup, 6),
                    "AAB_supply": round(occ_aab_sup, 6),
                    "BBB": round(occ_bbb, 6),
                }
                max_cf_occ = max(occ_aaa, occ_baa_sup, occ_interm, occ_aba_sup, occ_aab_sup, occ_bbb)
                pert_stage_lbl = (
                    "post_loading_measured_ago2_ip"
                    if post_loading_measured
                    else (
                        "post_loading_target_accessibility"
                        if perturbation_stage == "target_accessible_guide"
                        else "pre_loading_guide_supply"
                    )
                )
                disp_stage_lbl = (
                    "pre_loading_competitive_ago2_slot_displacement"
                    if abs(delta_up) > 1e-12
                    else "unchanged_zero"
                )
                sib_stage_lbl = (
                    "post_loading_loaded_risc_under_cellular_capacity"
                    if sib_re_solved
                    else "unchanged_zero"
                )
                oth_stage_lbl = (
                    "post_loading_loaded_risc_under_cellular_capacity"
                    if oth_re_solved
                    else "unchanged_zero"
                )
                counterfactual_equilibrium_summary = {
                    "counterfactualEquilibriumMode": cf_equilibrium_mode,
                    "interventionVariable": "channel_specific_supply_and_capacity_feasible_loaded_risc",
                    "counterfactualInterventionStage": "pre_loading_guide_supply_under_common_cellular_ago2_capacity",
                    "counterfactualInterventionMechanism": "hybrid_supply_and_capacity_feasible_loaded_risc_see_interventionStageByChannel",
                    "interventionStageByChannel": {
                        "perturbed": pert_stage_lbl,
                        "endogenous_displacement": disp_stage_lbl,
                        "sibling": sib_stage_lbl,
                        "other": oth_stage_lbl,
                        "perturbed_mirna_log2fc": pert_stage_lbl,
                        "endogenous_displacement_log2fc": disp_stage_lbl,
                        "sibling_family_log2fc": sib_stage_lbl,
                        "other_mirnas_log2fc": oth_stage_lbl,
                    },
                    "counterfactualInterventionOrder": {
                        "perturbed": pert_order_label,
                        "sibling": sib_order_label,
                        "other": oth_order_label,
                    },
                    "equilibriumResolvedChannels": True,
                    "siblingChannelReSolved": bool(sib_re_solved),
                    "otherChannelReSolved": bool(oth_re_solved),
                    "nonBindingChannelStrictlyZeroGuaranteed": True,
                    "counterfactualCellularAgo2OccupancyFractions": all_occs,
                    "maxCounterfactualCellularAgo2OccupancyFraction": round(max_cf_occ, 6),
                    "cellularCapacityRespectedAllStates": bool(max_cf_occ <= 1.0 + 1e-9),
                    "virtualExcessAgo2FractionOverCellularCapacity": 0.0,
                    "maxEndpointLoadedAgo2ErrorPerMrna": endpoint_loading_error,
                    "finiteBaselineAndPostSupplyIdentifiable": supply_identified,
                    "attributionReconstructionPassed": bool(max_recon_err <= 1e-8 and endpoint_loading_error <= 1e-8),
                    "maxEmpiricalReconstructionErrorLog2FC": round(max_recon_err, 10),
                    "maxEmpiricalReconstructionResidualLog2FC": round(max_recon_err, 10),
                }
                recomputed_cf_channels = True
            else:
                # Explicit virtual post-loading fixed mode (`fixed_post_loading_virtual`): reports excess AGO2 over cellular capacity!
                fixed_aaa = {m_c: float((per_guide_eq_a.get(m_c) or {}).get("loadedAgo2PerMrna", 0.0)) for m_c in all_eq_m}
                fixed_bbb = {m_c: float((per_guide_eq_b_init.get(m_c) or {}).get("loadedAgo2PerMrna", 0.0)) for m_c in all_eq_m}
                fixed_baa = {
                    m_c: (fixed_bbb[m_c] if m_c in pert_set_cf else fixed_aaa[m_c])
                    for m_c in all_eq_m
                }
                fixed_aba = {
                    m_c: (fixed_bbb[m_c] if m_c in sib_set_cf else fixed_aaa[m_c])
                    for m_c in all_eq_m
                }
                fixed_aab = {
                    m_c: (fixed_bbb[m_c] if (m_c not in pert_set_cf and m_c not in sib_set_cf) else fixed_aaa[m_c])
                    for m_c in all_eq_m
                }
                sim_aaa_v, occ_aaa_v = _run_cf_sim(base_weights, acc_cf=None, fix_cf=fixed_aaa, is_base_cf=True)
                cal_v = sim_aaa_v.get("baseline_subpop_calibration_by_gene")
                _da_v, corr_v, data_a_v, _ = _ec.compute_correction_and_data_a(sim_aaa_v["expression_rows"])
                sim_bbb_v, occ_bbb_v = _run_cf_sim(
                    variant_weights, acc_cf=target_accessible_fractions, fix_cf=fixed_bbb, base_cal_cf=cal_v
                )
                lfc_bbb_v = _lfc_vs_ref(sim_bbb_v, corr_v, data_a_v, sim_aaa_v)
                sim_baa_v, occ_baa_v = _run_cf_sim(
                    variant_weights, acc_cf=target_accessible_fractions, fix_cf=fixed_baa, base_cal_cf=cal_v
                )
                lfc_baa_v = _lfc_vs_ref(sim_baa_v, corr_v, data_a_v, sim_aaa_v)
                sib_shifted_any = any(abs(fixed_bbb.get(m_c, 0.0) - fixed_aaa.get(m_c, 0.0)) > 1e-13 for m_c in sib_set_cf)
                lfc_aba_v: dict[str, float] = {}
                occ_aba_v = occ_aaa_v
                if sib_shifted_any:
                    sim_aba_v, occ_aba_v = _run_cf_sim(variant_weights, acc_cf=None, fix_cf=fixed_aba, base_cal_cf=cal_v)
                    lfc_aba_v = _lfc_vs_ref(sim_aba_v, corr_v, data_a_v, sim_aaa_v)
                sim_aab_v, occ_aab_v = _run_cf_sim(variant_weights, acc_cf=None, fix_cf=fixed_aab, base_cal_cf=cal_v)
                lfc_aab_v = _lfc_vs_ref(sim_aab_v, corr_v, data_a_v, sim_aaa_v)
                max_occ_v = max(occ_aaa_v, occ_baa_v, occ_aba_v, occ_aab_v, occ_bbb_v)
                excess_v = max(0.0, max_occ_v - 1.0)
                if excess_v > 1e-6:
                    extra_warnings.append(
                        f"仮想装填固定モード容量超過注記 [virtual_post_loading_exceeds_ago2_capacity]: "
                        f"fixed_post_loading_virtual における混合反実仮想は細胞内AGO2容量の {max_occ_v * 100.0:.2f}% "
                        f"（追加必要AGO2 = +{excess_v * 100.0:.2f}%）を要するため、有限AGO2下の物理的介入としては解釈できません。"
                    )
                max_recon_v = 0.0
                for row_cf in data_b_rows:
                    if float(row_cf.get("dataA_tpm", 0.0)) <= 0.0:
                        continue
                    g_cf = str(row_cf["Gene_Symbol"])
                    p_lfc_cf = float(row_cf.get("primary_ago2_log2fc", 0.0) or 0.0)
                    lb_v = float(lfc_bbb_v.get(g_cf, 0.0))
                    pert_eq = float(lfc_baa_v.get(g_cf, 0.0))
                    sib_eq = float(lfc_aba_v.get(g_cf, 0.0))
                    oth_eq = float(lfc_aab_v.get(g_cf, 0.0))
                    nonlin_eq = lb_v - (pert_eq + sib_eq + oth_eq)
                    rec_v = p_lfc_cf - lb_v
                    if abs(rec_v) > max_recon_v:
                        max_recon_v = abs(rec_v)
                    row_cf["perturbed_mirna_log2fc"] = round(pert_eq, 6)
                    row_cf["endogenous_displacement_log2fc"] = round(sib_eq + oth_eq, 6)
                    row_cf["sibling_family_log2fc"] = round(sib_eq, 6)
                    row_cf["other_mirnas_log2fc"] = round(oth_eq, 6)
                    row_cf["nonlinear_interaction_log2fc"] = round(nonlin_eq, 6)
                    row_cf["attribution_reconstruction_error_log2fc"] = round(rec_v, 8)
                counterfactual_equilibrium_summary = {
                    "counterfactualEquilibriumMode": cf_equilibrium_mode,
                    "interventionVariable": "virtual_fixed_post_loading_amounts",
                    "counterfactualInterventionStage": "virtual_fixed_post_loading_amounts",
                    "counterfactualInterventionOrder": {
                        "perturbed": "forward_from_AAA",
                        "sibling": "forward_from_AAA" if sib_shifted_any else "unchanged",
                        "other": "forward_from_AAA",
                    },
                    "equilibriumResolvedChannels": True,
                    "siblingChannelReSolved": sib_shifted_any,
                    "counterfactualCellularAgo2OccupancyFractions": {
                        "AAA": round(occ_aaa_v, 6),
                        "BAA": round(occ_baa_v, 6),
                        "ABA": round(occ_aba_v, 6),
                        "AAB": round(occ_aab_v, 6),
                        "BBB": round(occ_bbb_v, 6),
                    },
                    "maxCounterfactualCellularAgo2OccupancyFraction": round(max_occ_v, 6),
                    "cellularCapacityRespectedAllStates": bool(max_occ_v <= 1.0 + 1e-9),
                    "virtualExcessAgo2FractionOverCellularCapacity": round(excess_v, 6),
                    "maxEmpiricalReconstructionErrorLog2FC": round(max_recon_v, 10),
                    "maxEmpiricalReconstructionResidualLog2FC": round(max_recon_v, 10),
                }
                recomputed_cf_channels = True

        # Whole-gene multi-site isoform co-occurrence bounds (`[isoform_min_log2fc, isoform_max_log2fc]`)
        # Per-gene `has_exp_iso` gating so an explicit profile on one gene NEVER collapses another gene's bounds!
        raw_iso_assumption = str(payload.get("isoformCooccurrenceAssumption") or "").strip().lower()
        if raw_iso_assumption not in {"", "cooccurrence_unknown", "tandem_apa_nested", "explicit_transcripts"}:
            raise ValueError(
                "isoformCooccurrenceAssumption must be 'cooccurrence_unknown', 'tandem_apa_nested', or 'explicit_transcripts'."
            )
        eff_iso_assumption = raw_iso_assumption or "cooccurrence_unknown"
        coupled_bound_scope_default = (
            "conditional_single_gene_other_genes_fixed"
            if bool(phys_cfg["target_depletion"])
            else "exact_marginal_independent_of_other_genes"
        )

        cf_sites_b_map: dict[str, list[list[Any]]] = simulation.get("counterfactual_gene_state") or {}
        thr_1_5x = math.log2(1.5)
        iso_ambig_genes: list[dict[str, Any]] = []
        iso_cand_flip_cnt = 0
        iso_sign_flip_cnt = 0
        iso_indeterminate_cnt = 0
        coupled_iso_resolved_cnt = 0
        max_iso_lfc_width = 0.0
        iso_sign_status_counts: Counter[str] = Counter()
        iso_cand_15_status_counts: Counter[str] = Counter()
        initial_snap_a = coupled_snap_a_from_recomp
        if initial_snap_a is None and not needs_recompute_a:
            initial_snap_a = _ec.get_cached_coupled_snap_a_in_memory(
                job_id,
                str(state.get("effectiveModelConfigHash") or ""),
                str(state.get("dbContentHash") or ""),
            )
        coupled_snap_a_cache: list[dict[str, Any] | None] = [initial_snap_a]

        def _get_coupled_snap_a() -> dict[str, Any] | None:
            if coupled_snap_a_cache[0] is not None:
                return coupled_snap_a_cache[0]
            sim_a_sn = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=base_weights,
                matching_mode=eff_matching_mode,
                max_mirna_molecules=eff_max_mirna,
                max_mrna_molecules=eff_max_mrna,
                active_mirna_fraction=active_fraction,
                repression_strength=repression_strength,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                observed_cellular_occupancy_measured=cellular_occ_obs_s2,
                seed=exec_seed,
                baseline_tpm=baseline_tpm,
                raw_mirna_weights=raw_base_weights,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                is_baseline_state=True,
                baseline_subpop_calibration_by_gene=(None if needs_recompute_a else baseline_subpop_cal_a),
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_bg_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                base_mirna_weight_sum=base_mirna_weight_sum,
                site_overlap_mode=site_overlap_mode,
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=user_site_aff_overrides,
                include_coupled_snapshot=True,
                only_coupled_snapshot=True,
                include_match_rows=False,
                point_prediction_only=True,
                skip_cf_sites=True,
                skip_isoform_bounds_and_alloc=True,
                skip_per_mirna_gene_maps=True,
                apo_ago2_turnover_ratio=apo_turn_s2,
                cds_decoy_demand_fraction=cds_decoy_s2,
                nonconserved_seed_sponge_fraction=seed_sponge_s2,
                precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                tissue_code=str(state.get("tissue") or "") or None,
                local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                initial_f_free_by_guide=(None if needs_recompute_a else init_f_free_a),
            )
            coupled_snap_a_cache[0] = sim_a_sn.get("_coupled_solver_snapshot")
            if not needs_recompute_a and coupled_snap_a_cache[0] is not None:
                _ec.cache_coupled_snap_a_in_memory(
                    job_id,
                    str(state.get("effectiveModelConfigHash") or ""),
                    str(state.get("dbContentHash") or ""),
                    coupled_snap_a_cache[0],
                )
            return coupled_snap_a_cache[0]

        # Precompute unnormalized baseline-calibrated survival ratio sum across transcriptome for O(1) rank-1 isoform updates (`E2`)
        _t0_sum_raw = max(1e-12, math.fsum(max(0.0, float(v)) for v in baseline_tpm.values()))
        _t0_norm_by_g: dict[str, float] = {
            str(gk): (max(0.0, float(tv)) / _t0_sum_raw) * 1_000_000.0 for gk, tv in baseline_tpm.items()
        }
        _surv_ratio_by_g: dict[str, float] = {}
        _data_a_by_g: dict[str, float] = {}
        for _rb_s in stage1_rows:
            _gs_s = str(_rb_s["Gene_Symbol"])
            _da_s = float(_rb_s.get("dataA_tpm") or 0.0)
            _db_s = float(_rb_s.get("dataB_tpm") or 0.0)
            _data_a_by_g[_gs_s] = _da_s
            _surv_ratio_by_g[_gs_s] = (_db_s / _da_s) if _da_s > 0.0 else 1.0
        # Exact closure: DataB_tpm_g = (T0_g * r_g) / sum_h(T0_h * r_h) * 1e6; solve global scale `gamma_norm` from positive row
        _gamma_norm_inv = 1.0
        for _rb_s in stage1_rows:
            _gs_s = str(_rb_s["Gene_Symbol"])
            _da_s = _data_a_by_g.get(_gs_s, 0.0)
            _db_s = float(_rb_s.get("dataB_tpm") or 0.0)
            if _da_s > 1.0 and _db_s > 0.0:
                _sa_u = float(survival_factor_a.get(_gs_s, 0.0)) if survival_factor_a else 0.0
                if _sa_u > 0.0 and coupled_snap_b is not None:
                    _gi_b_u = (coupled_snap_b.get("g2i") or {}).get(_gs_s, -1)
                    _m0_l = coupled_snap_b.get("m_conc_list") or []
                    _mss_l = coupled_snap_b.get("m_conc_ss_by_gi") or []
                    if 0 <= _gi_b_u < len(_m0_l) and _gi_b_u < len(_mss_l) and float(_m0_l[_gi_b_u]) > 0.0:
                        _true_sr = float(_mss_l[_gi_b_u]) / float(_m0_l[_gi_b_u])
                        if _true_sr > 0.0:
                            _gamma_norm_inv = _true_sr / (_db_s / _da_s)
                            break
        _true_surv_ratio_by_g: dict[str, float] = {
            gk: rv * _gamma_norm_inv for gk, rv in _surv_ratio_by_g.items()
        }
        _tot_weighted_surv_ratio = math.fsum(
            _t0_norm_by_g.get(gk, 0.0) * _true_surv_ratio_by_g.get(gk, 1.0) for gk in _t0_norm_by_g
        )

        def _resolve_coupled_isoform_lfc_with_residuals(
            g_sym: str,
            iso_prof_list: list[dict[str, Any]],
            tf_off: float,
        ) -> tuple[float, float, float]:
            if (
                continuous_survival_formula == "coupled_steady_state_kinetic"
                and coupled_kinetic_calibration_mode == "baseline_calibrated"
                and not masked_site_keys
                and not user_site_aff_overrides
                and coupled_snap_b is not None
                and (tf_cascade_eta <= 0.0 or len(coupled_snap_b.get("m_conc_list") or ()) >= 250)
                and not any(isinstance(ep.get("verifiedPhysicalDbSitesByOwner"), dict) for ep in iso_prof_list)
            ):
                snap_a_fast = _get_coupled_snap_a()
                if snap_a_fast is not None:
                    t0_g_v = _t0_norm_by_g.get(g_sym, 0.0)
                    sr_g_old = _true_surv_ratio_by_g.get(g_sym, 1.0)
                    da_g_v = _data_a_by_g.get(g_sym, t0_g_v)
                    fast_ans = _ec.solve_single_gene_coupled_isoform_fast(
                        g_sym,
                        iso_prof_list,
                        snap_a_fast,
                        coupled_snap_b,
                        isoform_retains_site_fn=_ec._isoform_entry_retains_site,
                        base_surv_ratio_sum_other=max(0.0, _tot_weighted_surv_ratio - t0_g_v * sr_g_old),
                        t0_tpm_g=t0_g_v,
                        orig_surv_ratio_g=sr_g_old,
                        data_a_tpm_g=da_g_v,
                    )
                    if fast_ans is not None:
                        return fast_ans[0] + tf_off, fast_ans[1], fast_ans[2]
            merged_iso_p = dict(utr_isoform_profiles or {})
            merged_iso_p[g_sym] = iso_prof_list
            sim_a_iso = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=base_weights,
                matching_mode=eff_matching_mode,
                max_mirna_molecules=eff_max_mirna,
                max_mrna_molecules=eff_max_mrna,
                active_mirna_fraction=active_fraction,
                observed_cellular_occupancy_measured=cellular_occ_obs_s2,
                repression_strength=repression_strength,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                seed=exec_seed,
                baseline_tpm=baseline_tpm,
                raw_mirna_weights=raw_base_weights,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                is_baseline_state=True,
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_bg_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=merged_iso_p,
                site_isoform_ratios=site_isoform_ratios,
                base_mirna_weight_sum=base_mirna_weight_sum,
                site_overlap_mode=site_overlap_mode,
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=user_site_aff_overrides,
                include_match_rows=False,
                point_prediction_only=True,
                apo_ago2_turnover_ratio=apo_turn_s2,
                cds_decoy_demand_fraction=cds_decoy_s2,
                nonconserved_seed_sponge_fraction=seed_sponge_s2,
                precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                tissue_code=str(state.get("tissue") or "") or None,
                local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
            )
            _da_r_iso, corr_r_iso, data_a_iso, _ = _ec.compute_correction_and_data_a(sim_a_iso["expression_rows"])
            sim_b_iso = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=variant_weights,
                matching_mode=eff_matching_mode,
                max_mirna_molecules=eff_max_mirna,
                max_mrna_molecules=eff_max_mrna,
                active_mirna_fraction=eff_active_fraction_b,
                observed_cellular_occupancy_measured=eff_occ_obs_b,
                repression_strength=repression_strength,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                seed=exec_seed,
                baseline_tpm=baseline_tpm,
                raw_mirna_weights=raw_base_weights,
                target_accessible_fractions=target_accessible_fractions,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                baseline_subpop_calibration_by_gene=sim_a_iso.get("baseline_subpop_calibration_by_gene"),
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_bg_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=merged_iso_p,
                site_isoform_ratios=site_isoform_ratios,
                base_mirna_weight_sum=base_mirna_weight_sum,
                site_overlap_mode=site_overlap_mode,
                fixed_loaded_risc_by_mirna=post_fixed_loaded_risc,
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=user_site_aff_overrides,
                include_match_rows=False,
                point_prediction_only=True,
                apo_ago2_turnover_ratio=apo_turn_s2,
                cds_decoy_demand_fraction=cds_decoy_s2,
                nonconserved_seed_sponge_fraction=seed_sponge_s2,
                precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                tissue_code=str(state.get("tissue") or "") or None,
                local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
            )
            s1_b_iso, _, _, _ = _ec.apply_correction_for_data_b(
                sim_b_iso["expression_rows"],
                corr_r_iso,
                data_a_iso,
                matched_data_a=sim_a_iso["matched_counts_by_gene"],
                corrected_virtual_mrna_a=float(sim_a_iso["summary"]["correctedVirtualMrnaMolecules"]),
                repression_data_a=sim_a_iso["repression_sums_by_gene"],
            )
            md_a = sim_a_iso["matching_diagnostics"]
            md_b = sim_b_iso["matching_diagnostics"]
            ago2_res = max(
                float(md_a["massConservationMaxError"]) if isinstance(md_a.get("massConservationMaxError"), (int, float)) else 0.0,
                float(md_b["massConservationMaxError"]) if isinstance(md_b.get("massConservationMaxError"), (int, float)) else 0.0,
            )
            mrna_res = max(
                float(md_a["mrnaSteadyStateMaxResidual"]) if isinstance(md_a.get("mrnaSteadyStateMaxResidual"), (int, float)) else 0.0,
                float(md_b["mrnaSteadyStateMaxResidual"]) if isinstance(md_b.get("mrnaSteadyStateMaxResidual"), (int, float)) else 0.0,
            )
            prim_iso_map = {
                str(r_iso_b["Gene_Symbol"]): (
                    float(r_iso_b["log2_fold_change"])
                    if isinstance(r_iso_b["log2_fold_change"], (int, float)) and math.isfinite(float(r_iso_b["log2_fold_change"]))
                    else 0.0
                )
                for r_iso_b in s1_b_iso
            }
            base_v = float(prim_iso_map.get(g_sym, 0.0))
            if tf_cascade_eta > 0.0:
                dt_iso: set[str] = set()
                dt_shares_iso: dict[str, float] = {}
                for pm_iso in perturbed_members:
                    for cand_iso in _ec.load_candidates(
                        conn,
                        pm_iso,
                        gene_ranks,
                        gene_isoform_ratios=gene_isoform_ratios,
                        utr_isoform_profiles=merged_iso_p,
                        site_isoform_ratios=site_isoform_ratios,
                        masked_site_keys=masked_site_keys,
                        physical_site_affinity_overrides=user_site_aff_overrides,
                    ):
                        dt_iso.add(cand_iso.gene_symbol)
                        dt_shares_iso[cand_iso.gene_symbol] = max(
                            dt_shares_iso.get(cand_iso.gene_symbol, 0.0),
                            max(0.0, min(1.0, float(cand_iso.mean_isoform_ratio))),
                        )
                casc_iso_map, _, _ = _ec.propagate_tf_cascade(
                    db_path,
                    prim_iso_map,
                    baseline_tpm,
                    dt_iso,
                    tf_cascade_eta,
                    tf_control_mode=tf_cascade_control,
                    direct_target_shares=dt_shares_iso,
                    conn=conn,
                )
                eff_tf_off = float(casc_iso_map.get(g_sym, 0.0))
                tot_iso_v = base_v + eff_tf_off
                if casc_iso_map and abs(tot_iso_v) <= 1e-9:
                    tot_iso_v = 0.0
                return tot_iso_v, ago2_res, mrna_res
            return base_v + tf_off, ago2_res, mrna_res

        def _resolve_coupled_isoform_lfc(g_sym: str, iso_prof_list: list[dict[str, Any]], tf_off: float) -> float:
            val_i, _ag_r, _mr_r = _resolve_coupled_isoform_lfc_with_residuals(g_sym, iso_prof_list, tf_off)
            return val_i

        tot_data_a_tpm = max(1.0, math.fsum(max(0.0, float(r_t.get("dataA_tpm", 0.0))) for r_t in data_b_rows))
        # Prioritize exact coupled-isoform budget on active TFs and largest-|log2FC| direct targets, NEVER high-TPM housekeeping genes (`B-04`)!
        priority_coupled_iso_genes = set(
            _ec.prioritize_all_genes_without_alpha_truncation(
                [
                    str(r_p["Gene_Symbol"])
                    for r_p in data_b_rows
                    if float(r_p.get("dataA_tpm") or 0.0) > 0.0
                    and abs(float(r_p.get("log2_fold_change") or 0.0)) > 1e-6
                ],
                direct_target_genes=direct_target_genes,
                tf_regulator_genes=set(HUMAN_TF_REGULATORS),
                baseline_tpm=baseline_tpm,
                effect_by_gene={str(r_p["Gene_Symbol"]): abs(float(r_p.get("log2_fold_change") or 0.0)) for r_p in data_b_rows},
            )[:8]
        )
        raw_iso_bounds_mode = str(
            payload.get("computeIsoformBounds")
            or (payload.get("options") if isinstance(payload.get("options"), dict) else {}).get("computeIsoformBounds")
            or "auto"
        ).strip().lower()
        if raw_iso_bounds_mode not in {"auto", "full", "off"}:
            raw_iso_bounds_mode = "auto"
        auto_fast_iso_filter = bool(
            raw_iso_bounds_mode == "auto"
            and utr_usage_mode == "reference_db_default"
            and not step2_supplied_utr_seqs
            and not utr_isoform_profiles
            and not site_isoform_ratios
            and not gene_isoform_ratios
            and not user_site_aff_overrides
            and len(baseline_tpm) >= 1000
        )
        for row in data_b_rows:
            row["effective_model_config_hash"] = eff_hash_step2
            g = str(row["Gene_Symbol"])
            mid_lfc = (
                float(row["log2_fold_change"])
                if isinstance(row["log2_fold_change"], (int, float)) and math.isfinite(float(row["log2_fold_change"]))
                else 0.0
            )
            tf_lfc_row = float(row.get("tf_cascade_log2fc", 0.0) or 0.0)
            has_exp_iso = utr_isoform_profiles is not None and g in utr_isoform_profiles
            gene_iso_assumption = "explicit_transcripts" if has_exp_iso else eff_iso_assumption
            skip_iso_row = point_prediction_only_s2 or raw_iso_bounds_mode == "off"
            skip_iso_row_eff = bool(
                skip_iso_row
                or (
                    auto_fast_iso_filter
                    and g not in priority_coupled_iso_genes
                    and (
                        (abs(mid_lfc - tf_lfc_row) < 0.05)
                        if (g in direct_target_genes)
                        else (abs(mid_lfc - tf_lfc_row) < 0.20)
                    )
                )
            )
            cf_a_g = None if skip_iso_row_eff else (counterfactual_sites_a or {}).get(g)
            cf_b_g = None if skip_iso_row_eff else cf_sites_b_map.get(g)
            comb_cf_g = [] if skip_iso_row_eff else ((cf_a_g or []) + (cf_b_g or []))
            has_ambig_site = (not skip_iso_row_eff) and len(comb_cf_g) >= 2 and any(
                1e-9 < float(ent[4]) < 1.0 - 1e-9 for ent in comb_cf_g
            )
            _cached_apa_pair_g: tuple[float, float] | None = None
            if (
                (not skip_iso_row_eff)
                and eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
                and not has_exp_iso
                and gene_iso_assumption == "cooccurrence_unknown"
                and has_ambig_site
                and float(row.get("dataA_tpm", 0.0)) > 0.0
            ):
                res_iso = _ec.evaluate_shared_isoform_lfc_bounds(
                    cf_a_g,
                    cf_b_g,
                    mid_lfc=mid_lfc,
                    tf_lfc_offset=tf_lfc_row,
                    survival_formula=continuous_survival_formula,
                    coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                    overlap_mode=eff_ov_for_cf,
                    steric_gap_nt=eff_steric_gap_for_cf,
                    close_site_mode=close_site_interaction_mode,
                )
                iso_min = float(res_iso["minLog2FC"])
                iso_max = float(res_iso["maxLog2FC"])
                achieved_min = min(mid_lfc, iso_min)
                achieved_max = max(mid_lfc, iso_max)
                cand_min_prof: list[dict[str, Any]] | None = res_iso.get("minIsoformProfiles")
                cand_max_prof: list[dict[str, Any]] | None = res_iso.get("maxIsoformProfiles")
                lfc_nest = float(res_iso["nestedSharedLog2FC"])
                lfc_disp = float(res_iso["dispersedSharedLog2FC"])
                fw_max = float(res_iso["maxPairwiseFrechetWidth"])
                k_amb_g = int(res_iso["ambiguousPhysicalSiteCount"])
                bound_guarantee = str(res_iso["boundGuarantee"])
                cert_global = bool(res_iso["certifiedGlobalBounds"])
                bound_scope = (
                    "exact_marginal_unique" if k_amb_g <= 1 else coupled_bound_scope_default
                )

                if bool(phys_cfg["target_depletion"]) and k_amb_g >= 2:
                    is_unchanged_gene = abs(iso_max - iso_min) <= 1e-12 and abs(mid_lfc - tf_lfc_row) <= 1e-12
                    if is_unchanged_gene:
                        pass
                    elif (
                        not bool(res_iso["hasOverlappingAmbiguousSites"])
                        and continuous_survival_formula != "coupled_steady_state_kinetic"
                    ):
                        pass
                    elif k_amb_g == 2 and coupled_snap_b is not None:
                        has_user_iso_override_2 = bool(
                            (site_isoform_ratios is not None and g in site_isoform_ratios)
                            or (gene_isoform_ratios is not None and g in gene_isoform_ratios)
                        )
                        n_expr_genes_snap = len(coupled_snap_b.get("m_conc_list") or ())
                        run_full_2site_bnb = bool(
                            continuous_survival_formula != "coupled_steady_state_kinetic"
                            or (
                                len(coupled_snap_b.get("active_group_records") or ()) <= 48
                                and (has_user_iso_override_2 or n_expr_genes_snap <= 250)
                            )
                        )
                        snap_a_cur = _get_coupled_snap_a() if run_full_2site_bnb else None
                        bnb_delegated = False
                        if run_full_2site_bnb and snap_a_cur is not None:
                            bnb_res = _ec._evaluate_1d_coupled_2site_isoform_bounds(
                                g,
                                res_iso,
                                snap_a_cur,
                                coupled_snap_b,
                                tf_lfc_offset=tf_lfc_row,
                            )
                            if bool(bnb_res.get("delegatedLargeTranscriptome")):
                                bnb_delegated = True
                            else:
                                coupled_iso_resolved_cnt += 1
                                achieved_min = min(mid_lfc, float(bnb_res.get("innerMinLog2FC", bnb_res.get("minLog2FC", iso_min))))
                                achieved_max = max(mid_lfc, float(bnb_res.get("innerMaxLog2FC", bnb_res.get("maxLog2FC", iso_max))))
                                iso_min = min(achieved_min, float(bnb_res.get("minLog2FC", achieved_min)))
                                iso_max = max(achieved_max, float(bnb_res.get("maxLog2FC", achieved_max)))
                                if bnb_res.get("minIsoformProfiles") is not None:
                                    cand_min_prof = bnb_res.get("minIsoformProfiles")
                                if bnb_res.get("maxIsoformProfiles") is not None:
                                    cand_max_prof = bnb_res.get("maxIsoformProfiles")
                                bound_guarantee = str(bnb_res["boundGuarantee"])
                                cert_global = bool(bnb_res["certifiedGlobalBounds"])
                        if not (run_full_2site_bnb and snap_a_cur is not None and not bnb_delegated):
                            min_prof_2 = res_iso.get("minIsoformProfiles")
                            max_prof_2 = res_iso.get("maxIsoformProfiles")
                            if (
                                continuous_survival_formula == "coupled_steady_state_kinetic"
                                and (has_user_iso_override_2 or g in priority_coupled_iso_genes)
                                and coupled_iso_resolved_cnt < 8
                                and min_prof_2
                                and max_prof_2
                            ):
                                coupled_iso_resolved_cnt += 1
                                lfc_2_min = _resolve_coupled_isoform_lfc(g, min_prof_2, tf_lfc_row)
                                lfc_2_max = _resolve_coupled_isoform_lfc(g, max_prof_2, tf_lfc_row)
                                mid_prof_2 = [
                                    {**dict(e_p), "expressionShare": 0.5 * float(e_p["expressionShare"])}
                                    for e_p in (min_prof_2 + max_prof_2)
                                ]
                                lfc_2_mid = _resolve_coupled_isoform_lfc(g, mid_prof_2, tf_lfc_row)
                                pts_2 = [(lfc_2_min, min_prof_2), (lfc_2_max, max_prof_2), (lfc_2_mid, mid_prof_2)]
                                cand_min_prof = min(pts_2, key=lambda kv: kv[0])[1]
                                cand_max_prof = max(pts_2, key=lambda kv: kv[0])[1]
                                achieved_min = min(mid_lfc, lfc_2_min, lfc_2_max, lfc_2_mid)
                                achieved_max = max(mid_lfc, lfc_2_min, lfc_2_max, lfc_2_mid)
                                iso_min = achieved_min
                                iso_max = achieved_max
                            elif continuous_survival_formula == "coupled_steady_state_kinetic":
                                # Preserve genuine shared-mixture + bidirectional Schur/Woodbury rank-1 coupled bounds (`B-04`)
                                w_lo_2, w_hi_2 = _ec._refine_isoform_bounds_via_woodbury_snap(
                                    g, res_iso, _get_coupled_snap_a(), coupled_snap_b, mid_lfc
                                )
                                achieved_min = min(mid_lfc, float(res_iso["minLog2FC"]))
                                achieved_max = max(mid_lfc, float(res_iso["maxLog2FC"]))
                                iso_min = min(achieved_min, w_lo_2)
                                iso_max = max(achieved_max, w_hi_2)
                            bound_guarantee = "sampled_shared_configurations_range_only"
                            cert_global = False
                    else:
                        min_prof = res_iso.get("minIsoformProfiles")
                        max_prof = res_iso.get("maxIsoformProfiles")
                        has_user_iso_override = bool(
                            (site_isoform_ratios is not None and g in site_isoform_ratios)
                            or (gene_isoform_ratios is not None and g in gene_isoform_ratios)
                        )
                        m_share_g = max(0.0, float(row.get("dataA_tpm", 0.0))) / tot_data_a_tpm
                        run_k3_sample = (
                            (has_user_iso_override or g in priority_coupled_iso_genes)
                            if continuous_survival_formula == "coupled_steady_state_kinetic"
                            else (has_user_iso_override or m_share_g >= 0.01)
                        )
                        if run_k3_sample and coupled_iso_resolved_cnt < 8 and min_prof and max_prof:
                            coupled_iso_resolved_cnt += 1
                            lfc_c_min = _resolve_coupled_isoform_lfc(g, min_prof, tf_lfc_row)
                            lfc_c_max = _resolve_coupled_isoform_lfc(g, max_prof, tf_lfc_row)
                            mid_prof = [
                                {**dict(e_p), "expressionShare": 0.5 * float(e_p["expressionShare"])}
                                for e_p in (min_prof + max_prof)
                            ]
                            lfc_c_mid = _resolve_coupled_isoform_lfc(g, mid_prof, tf_lfc_row)
                            pts_3 = [(lfc_c_min, min_prof), (lfc_c_max, max_prof), (lfc_c_mid, mid_prof)]
                            cand_min_prof = min(pts_3, key=lambda kv: kv[0])[1]
                            cand_max_prof = max(pts_3, key=lambda kv: kv[0])[1]
                            achieved_min = min(mid_lfc, lfc_c_min, lfc_c_max, lfc_c_mid)
                            achieved_max = max(mid_lfc, lfc_c_min, lfc_c_max, lfc_c_mid)
                            iso_min = achieved_min
                            iso_max = achieved_max
                        elif continuous_survival_formula == "coupled_steady_state_kinetic":
                            w_lo_k, w_hi_k = _ec._refine_isoform_bounds_via_woodbury_snap(
                                g, res_iso, _get_coupled_snap_a(), coupled_snap_b, mid_lfc
                            )
                            achieved_min = min(mid_lfc, float(res_iso["minLog2FC"]))
                            achieved_max = max(mid_lfc, float(res_iso["maxLog2FC"]))
                            iso_min = min(achieved_min, w_lo_k)
                            iso_max = max(achieved_max, w_hi_k)
                        bound_guarantee = "sampled_shared_configurations_range_only"
                        cert_global = False

                # Constructive forward A/B witness verification for every candidate `sign_flip_confirmed` (Stage 4):
                # requires explicit opposite-sign forward A/B evaluations with AGO2 residual <= 1e-13 and mRNA SS residual <= 1e-12!
                witness_audit: dict[str, Any] | None = None
                sign_flip_verified = False
                if achieved_min < -1e-7 and achieved_max > 1e-7:
                    if cand_min_prof and cand_max_prof:
                        v_neg, ag_neg, mr_neg = _resolve_coupled_isoform_lfc_with_residuals(g, cand_min_prof, tf_lfc_row)
                        v_pos, ag_pos, mr_pos = _resolve_coupled_isoform_lfc_with_residuals(g, cand_max_prof, tf_lfc_row)
                        if v_neg > v_pos:
                            v_neg, v_pos = v_pos, v_neg
                            cand_min_prof, cand_max_prof = cand_max_prof, cand_min_prof
                            ag_neg, ag_pos = ag_pos, ag_neg
                            mr_neg, mr_pos = mr_pos, mr_neg
                        # Also check default nested configuration (`mid_lfc`) if one endpoint did not cross zero
                        md_main = simulation["matching_diagnostics"]
                        ag_mid = float(md_main["massConservationMaxError"]) if isinstance(md_main.get("massConservationMaxError"), (int, float)) else 0.0
                        mr_mid = float(md_main["mrnaSteadyStateMaxResidual"]) if isinstance(md_main.get("mrnaSteadyStateMaxResidual"), (int, float)) else 0.0
                        max_ag_w = max(ag_neg, ag_pos, ag_mid)
                        max_mr_w = max(mr_neg, mr_pos, mr_mid)
                        eff_neg_v = min(v_neg, mid_lfc)
                        eff_pos_v = max(v_pos, mid_lfc)
                        if eff_neg_v < -1e-7 and eff_pos_v > 1e-7 and max_ag_w <= 1e-13 and max_mr_w <= 1e-12:
                            sign_flip_verified = True
                            achieved_min = min(achieved_min, eff_neg_v)
                            achieved_max = max(achieved_max, eff_pos_v)
                            iso_min = min(iso_min, achieved_min)
                            iso_max = max(iso_max, achieved_max)
                            witness_audit = {
                                "witnessVerified": True,
                                "negativeWitnessProfile": cand_min_prof,
                                "positiveWitnessProfile": cand_max_prof,
                                "verifiedForwardNegativeLog2FC": round(eff_neg_v, 6),
                                "verifiedForwardPositiveLog2FC": round(eff_pos_v, 6),
                                "maxAgo2ConservationResidual": float(f"{max_ag_w:.3e}"),
                                "maxMrnaSteadyStateResidual": float(f"{max_mr_w:.3e}"),
                            }
                        else:
                            # Downgrade unverified sign flip to `unresolved`!
                            achieved_min = mid_lfc if not (max_ag_w <= 1e-13 and max_mr_w <= 1e-12) else min(v_neg, v_pos, mid_lfc)
                            achieved_max = mid_lfc if not (max_ag_w <= 1e-13 and max_mr_w <= 1e-12) else max(v_neg, v_pos, mid_lfc)
                            witness_audit = {
                                "witnessVerified": False,
                                "verifiedForwardNegativeLog2FC": round(eff_neg_v, 6),
                                "verifiedForwardPositiveLog2FC": round(eff_pos_v, 6),
                                "maxAgo2ConservationResidual": float(f"{max_ag_w:.3e}"),
                                "maxMrnaSteadyStateResidual": float(f"{max_mr_w:.3e}"),
                            }

                outer_min_out: float | None = round(iso_min, 8) if cert_global else None
                outer_max_out: float | None = round(iso_max, 8) if cert_global else None
                ach_min_out = round(achieved_min, 8)
                ach_max_out = round(achieved_max, 8)
                iso_w = iso_max - iso_min

                # Separate sign robustness (`sign_flip_confirmed` / `sign_flip_excluded` / `unresolved`)
                # from 1.5x candidate threshold status (Reviewer Item 2 & Stage 4)
                if sign_flip_verified:
                    sign_status = "sign_flip_confirmed"
                    dir_rob_out: bool | str = False
                    iso_sign_flip_cnt += 1
                elif achieved_min < -1e-7 and achieved_max > 1e-7:
                    # Candidate sign flip without verified explicit coordinate witness -> `unresolved`, NEVER false `sign_flip_confirmed`!
                    sign_status = "unresolved"
                    dir_rob_out = "indeterminate"
                elif cert_global and (
                    iso_min > 1e-7
                    or iso_max < -1e-7
                    or (abs(iso_min) <= 1e-11 and abs(iso_max) <= 1e-11)
                ):
                    sign_status = "sign_flip_excluded"
                    dir_rob_out = True
                else:
                    sign_status = "unresolved"
                    dir_rob_out = "indeterminate"

                has_ach_ge_15 = any(abs(v_a) >= thr_1_5x - 1e-9 for v_a in (mid_lfc, achieved_min, achieved_max))
                has_ach_lt_15 = (
                    any(abs(v_a) < thr_1_5x - 1e-9 for v_a in (mid_lfc, achieved_min, achieved_max))
                    or (achieved_min < 0.0 < achieved_max)
                )
                if has_ach_ge_15 and has_ach_lt_15:
                    cand_15_status = "threshold_1_5x_flip_confirmed"
                    thr_15_rob_out: bool | str = False
                elif cert_global and (iso_min >= thr_1_5x - 1e-9 or iso_max <= -(thr_1_5x - 1e-9)):
                    cand_15_status = "robustly_included_1_5x"
                    thr_15_rob_out = True
                elif cert_global and max(abs(iso_min), abs(iso_max)) < thr_1_5x - 1e-9:
                    cand_15_status = "robustly_excluded_1_5x"
                    thr_15_rob_out = True
                else:
                    cand_15_status = "unresolved"
                    thr_15_rob_out = "indeterminate"

                iso_sign_status_counts[sign_status] += 1
                iso_cand_15_status_counts[cand_15_status] += 1

                if thr_15_rob_out is False or (cand_15_status == "robustly_included_1_5x" and dir_rob_out is False):
                    iso_cand_flip_cnt += 1
                if dir_rob_out is False or thr_15_rob_out is False:
                    cand_rob_out: bool | str = False
                elif dir_rob_out is True and thr_15_rob_out is True:
                    cand_rob_out = True
                else:
                    cand_rob_out = "indeterminate"
                    iso_indeterminate_cnt += 1

                guarantee_label = _ec.ISOFORM_BOUND_GUARANTEE_LABELS.get(
                    bound_guarantee, _ec.ISOFORM_BOUND_GUARANTEE_LABELS["sampled_shared_configurations_range_only"]
                )
                scope_label = _ec.ISOFORM_BOUND_SCOPE_LABELS.get(bound_scope, bound_scope)
                row["isoform_min_log2fc"] = round(iso_min, 8)
                row["isoform_max_log2fc"] = round(iso_max, 8)
                row["isoform_outer_min_log2fc"] = outer_min_out
                row["isoform_outer_max_log2fc"] = outer_max_out
                row["isoform_achieved_min_log2fc"] = ach_min_out
                row["isoform_achieved_max_log2fc"] = ach_max_out
                row["isoform_sign_status"] = sign_status
                row["isoform_direction_robust"] = dir_rob_out
                row["isoform_candidate_1_5x_status"] = cand_15_status
                row["isoform_threshold_1_5x_robust"] = thr_15_rob_out
                row["isoform_candidate_inclusion_robust"] = cand_rob_out
                row["isoform_bound_guarantee"] = bound_guarantee
                row["isoform_bound_scope"] = bound_scope
                row["utr_only_enclosure_certified"] = bool(cert_global)
                if iso_w > 1e-5 or fw_max > 1e-6 or sign_status == "sign_flip_confirmed":
                    if iso_w > max_iso_lfc_width:
                        max_iso_lfc_width = iso_w
                    iso_ambig_genes.append(
                        {
                            "Gene_Symbol": g,
                            "ambiguousPhysicalSiteCount": k_amb_g,
                            "nestedLog2FC": round(lfc_nest, 4),
                            "dispersedLog2FC": round(lfc_disp, 4),
                            "minLog2FC": round(iso_min, 4),
                            "maxLog2FC": round(iso_max, 4),
                            "outerMinLog2FC": outer_min_out,
                            "outerMaxLog2FC": outer_max_out,
                            "achievedMinLog2FC": ach_min_out,
                            "achievedMaxLog2FC": ach_max_out,
                            "boundWidthLog2FC": round(iso_w, 4),
                            "boundGuarantee": bound_guarantee,
                            "boundGuaranteeLabel": guarantee_label,
                            "boundScope": bound_scope,
                            "boundScopeLabel": scope_label,
                            "signStatus": sign_status,
                            "signStatusLabel": _ec.ISOFORM_SIGN_STATUS_LABELS.get(sign_status, sign_status),
                            "directionRobust": dir_rob_out,
                            "candidate1_5xStatus": cand_15_status,
                            "candidate1_5xStatusLabel": _ec.ISOFORM_CANDIDATE_1_5X_STATUS_LABELS.get(cand_15_status, cand_15_status),
                            "threshold1_5xRobust": thr_15_rob_out,
                            "candidateInclusionRobust": cand_rob_out,
                            "signFlipWitnessAudit": witness_audit,
                            "apaDisambiguationQpcrAssay": _ec.design_apa_witness_qpcr_assay(
                                gene_symbol=g,
                                short_utr_log2fc=ach_max_out if abs(ach_min_out) >= abs(ach_max_out) else ach_min_out,
                                long_utr_log2fc=ach_min_out if abs(ach_min_out) >= abs(ach_max_out) else ach_max_out,
                                site_spans_1based=[
                                    (int(ent[2]), int(ent[3]))
                                    for ent in comb_cf_g
                                    if len(ent) >= 4 and isinstance(ent[2], (int, float)) and isinstance(ent[3], (int, float)) and int(ent[3]) > 0
                                ],
                                isoform_bound_scope=bound_scope,
                            ),
                        }
                    )
            else:
                has_pinned_apa_u = bool(
                    has_exp_iso
                    or (gene_isoform_ratios is not None and g in gene_isoform_ratios)
                    or (site_isoform_ratios is not None and g in site_isoform_ratios)
                )
                distal_airs_u = [
                    float(ent[4]) for ent in comb_cf_g if 1e-6 < float(ent[4]) < 1.0 - 1e-6
                ]
                has_unmeasured_distal_apa = bool(
                    (not skip_iso_row_eff)
                    and (not has_pinned_apa_u)
                    and distal_airs_u
                    and abs(mid_lfc - tf_lfc_row) > 1e-6
                )
                guar_u = "explicit_transcripts_provided" if has_exp_iso else "exact_unique_configuration"
                scope_u = (
                    "explicit_gene_transcript_profile"
                    if has_exp_iso
                    else ("unmeasured_distal_apa_interval" if has_unmeasured_distal_apa else "exact_marginal_unique")
                )
                if has_unmeasured_distal_apa:
                    apa_lo_v, apa_hi_v = _ec.evaluate_tandem_apa_threshold_sweep_bounds(
                        cf_a_g,
                        cf_b_g,
                        mid_lfc=mid_lfc,
                        tf_lfc_offset=tf_lfc_row,
                        survival_formula=continuous_survival_formula,
                        overlap_mode=eff_ov_for_cf,
                        steric_gap_nt=eff_steric_gap_for_cf,
                        close_site_mode=close_site_interaction_mode,
                    )
                    _cached_apa_pair_g = (apa_lo_v, apa_hi_v)
                    row["apa_unmeasured_min_log2fc"] = round(apa_lo_v, 8)
                    row["apa_unmeasured_max_log2fc"] = round(apa_hi_v, 8)
                    min_abs_apa = 0.0 if (apa_lo_v <= 0.0 <= apa_hi_v) else min(abs(apa_lo_v), abs(apa_hi_v))
                    max_abs_apa = max(abs(apa_lo_v), abs(apa_hi_v))
                    crosses_15_apa = bool(min_abs_apa < thr_1_5x - 1e-9 and max_abs_apa >= thr_1_5x - 1e-9)
                    if abs(mid_lfc) >= thr_1_5x - 1e-9 and crosses_15_apa:
                        det_c15 = "apa_assumption_dependent_1_5x"
                        thr_15_rob_u = False
                        cand_inc_rob_u: bool | str = False
                    else:
                        det_c15 = "robustly_included_1_5x" if abs(mid_lfc) >= thr_1_5x - 1e-9 else "robustly_excluded_1_5x"
                        thr_15_rob_u = not crosses_15_apa
                        cand_inc_rob_u = not crosses_15_apa
                else:
                    row["apa_unmeasured_min_log2fc"] = round(mid_lfc, 8)
                    row["apa_unmeasured_max_log2fc"] = round(mid_lfc, 8)
                    det_c15 = (
                        "robustly_included_1_5x" if abs(mid_lfc) >= thr_1_5x - 1e-9 else "robustly_excluded_1_5x"
                    )
                    thr_15_rob_u = True
                    cand_inc_rob_u = True
                row["isoform_min_log2fc"] = round(mid_lfc, 8)
                row["isoform_max_log2fc"] = round(mid_lfc, 8)
                row["isoform_outer_min_log2fc"] = round(mid_lfc, 8)
                row["isoform_outer_max_log2fc"] = round(mid_lfc, 8)
                row["isoform_achieved_min_log2fc"] = round(mid_lfc, 8)
                row["isoform_achieved_max_log2fc"] = round(mid_lfc, 8)
                row["isoform_sign_status"] = "sign_flip_excluded"
                row["isoform_direction_robust"] = True
                row["isoform_candidate_1_5x_status"] = det_c15
                row["isoform_threshold_1_5x_robust"] = thr_15_rob_u
                row["isoform_candidate_inclusion_robust"] = cand_inc_rob_u
                row["isoform_bound_guarantee"] = guar_u
                row["isoform_bound_scope"] = scope_u
                row["utr_only_enclosure_certified"] = True

            # Unified Exact Tandem-APA Threshold Sweep (`P1-02`) across BOTH 1-site and multi-site genes
            has_pinned_apa_all = bool(
                has_exp_iso
                or (gene_isoform_ratios is not None and g in gene_isoform_ratios)
                or (site_isoform_ratios is not None and g in site_isoform_ratios)
            )
            distal_airs_all = [float(ent[4]) for ent in comb_cf_g if 1e-6 < float(ent[4]) < 1.0 - 1e-6]
            if (not skip_iso_row_eff) and (not has_pinned_apa_all) and distal_airs_all and abs(mid_lfc - tf_lfc_row) > 1e-6:
                if _cached_apa_pair_g is not None:
                    apa_lo_all, apa_hi_all = _cached_apa_pair_g
                else:
                    apa_lo_all, apa_hi_all = _ec.evaluate_tandem_apa_threshold_sweep_bounds(
                        cf_a_g,
                        cf_b_g,
                        mid_lfc=mid_lfc,
                        tf_lfc_offset=tf_lfc_row,
                        survival_formula=continuous_survival_formula,
                        overlap_mode=eff_ov_for_cf,
                        steric_gap_nt=eff_steric_gap_for_cf,
                        close_site_mode=close_site_interaction_mode,
                    )
                row["apa_unmeasured_min_log2fc"] = round(apa_lo_all, 6)
                row["apa_unmeasured_max_log2fc"] = round(apa_hi_all, 6)
                min_abs_all = 0.0 if (apa_lo_all <= 0.0 <= apa_hi_all) else min(abs(apa_lo_all), abs(apa_hi_all))
                max_abs_all = max(abs(apa_lo_all), abs(apa_hi_all))
                row["apa_assumption_dependent_1_5x"] = bool(
                    min_abs_all < thr_1_5x - 1e-9 and max_abs_all >= thr_1_5x - 1e-9
                )
            else:
                row["apa_unmeasured_min_log2fc"] = round(mid_lfc, 6)
                row["apa_unmeasured_max_log2fc"] = round(mid_lfc, 6)
                row["apa_assumption_dependent_1_5x"] = False
        iso_ambig_genes.sort(key=lambda x: (-float(x["boundWidthLog2FC"]), str(x["Gene_Symbol"])))
        isoform_cooccurrence_summary = {
            "isoformCooccurrenceAssumption": eff_iso_assumption,
            "explicitProfileGeneCount": len(utr_isoform_profiles) if utr_isoform_profiles else 0,
            "utrUsageMode": utr_usage_mode,
            "boundScope": coupled_bound_scope_default,
            "boundScopeLabel": _ec.ISOFORM_BOUND_SCOPE_LABELS.get(coupled_bound_scope_default, coupled_bound_scope_default),
            "boundGuaranteeLabels": dict(_ec.ISOFORM_BOUND_GUARANTEE_LABELS),
            "signStatusLabels": dict(_ec.ISOFORM_SIGN_STATUS_LABELS),
            "candidate1_5xStatusLabels": dict(_ec.ISOFORM_CANDIDATE_1_5X_STATUS_LABELS),
            "optimizationMethod": "shared_mixture_charnes_cooper_lfp_with_1d_coupled_moore_and_krawczyk_interval_bnb",
            "maxExactAmbiguousSites": MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES,
            "ambiguousGeneCount": len(iso_ambig_genes),
            "coupledDepletionReSolvedGeneCount": coupled_iso_resolved_cnt,
            "indeterminateRobustnessGeneCount": iso_indeterminate_cnt,
            "maxLog2fcBoundWidth": round(max_iso_lfc_width, 6),
            "candidateInclusionFlipCount1_5x": iso_cand_flip_cnt,
            "signFlipCount": iso_sign_flip_cnt,
            "signStatusCounts": dict(iso_sign_status_counts),
            "candidate1_5xStatusCounts": dict(iso_cand_15_status_counts),
            "topAmbiguousGenes": iso_ambig_genes[:15],
        }

        candidate_table_effect_layer = (
            "total_primary_plus_tf_cascade" if tf_cascade_eta > 0.0 else "primary_mre_only"
        )

        # Initialize separate primary-MRE bounds (`primary_isoform_*`) vs candidate-table total-effect bounds (`isoform_*`),
        # and preserve UTR-only conditional bounds in `utr_only_*` BEFORE joint `(UTR share, site affinity)` updates!
        def _classify_sign_and_15_from_interval(
            v_lo: float,
            v_hi: float,
            *,
            certified: bool,
            verified_flip: bool,
        ) -> tuple[str, str]:
            if verified_flip and v_lo < -1e-6 and v_hi > 1e-6:
                s_st = "sign_flip_confirmed"
            elif v_lo < -1e-6 and v_hi > 1e-6:
                s_st = "unresolved"
            elif certified and (v_lo > 1e-7 or v_hi < -1e-7 or (abs(v_lo) <= 1e-11 and abs(v_hi) <= 1e-11)):
                s_st = "sign_flip_excluded"
            else:
                s_st = "unresolved"
            mx_a = max(abs(v_lo), abs(v_hi))
            mn_a = 0.0 if (v_lo <= 0.0 <= v_hi) else min(abs(v_lo), abs(v_hi))
            if mn_a < thr_1_5x - 1e-9 and mx_a >= thr_1_5x - 1e-9:
                c_st = "threshold_1_5x_flip_confirmed"
            elif not certified:
                c_st = "unresolved"
            elif mn_a >= thr_1_5x - 1e-9 and (v_lo * v_hi > 0.0):
                c_st = "robustly_included_1_5x"
            else:
                c_st = "robustly_excluded_1_5x"
            return s_st, c_st

        # If TF cascade is active and any TF regulator has Stage-1 DB co-occurrence bounds (`primary_lo < primary_hi`),
        # propagate the exact TF primary interval through the monotonic `tanh` TF network to enclose total `log2_fold_change`!
        tf_coocc_delta_bounds: dict[str, tuple[float, float, bool]] = {}
        for row_u0 in data_b_rows:
            tf_off_0 = float(row_u0.get("tf_cascade_log2fc", 0.0) or 0.0)
            i_lo_0 = float(row_u0.get("isoform_min_log2fc", 0.0) or 0.0)
            i_hi_0 = float(row_u0.get("isoform_max_log2fc", 0.0) or 0.0)
            a_lo_0 = float(row_u0.get("isoform_achieved_min_log2fc", i_lo_0) or 0.0)
            a_hi_0 = float(row_u0.get("isoform_achieved_max_log2fc", i_hi_0) or 0.0)
            p_lo_0 = round(i_lo_0 - tf_off_0, 8)
            p_hi_0 = round(i_hi_0 - tf_off_0, 8)
            pa_lo_0 = round(a_lo_0 - tf_off_0, 8)
            pa_hi_0 = round(a_hi_0 - tf_off_0, 8)
            cert_0 = row_u0.get("isoform_outer_min_log2fc") is not None
            p_ss_0, p_c15_0 = _classify_sign_and_15_from_interval(
                p_lo_0,
                p_hi_0,
                certified=cert_0,
                verified_flip=(pa_lo_0 < -1e-6 and pa_hi_0 > 1e-6 and row_u0.get("isoform_sign_status") == "sign_flip_confirmed"),
            )
            row_u0["primary_isoform_min_log2fc"] = p_lo_0
            row_u0["primary_isoform_max_log2fc"] = p_hi_0
            row_u0["primary_isoform_outer_min_log2fc"] = round(p_lo_0, 6) if cert_0 else None
            row_u0["primary_isoform_outer_max_log2fc"] = round(p_hi_0, 6) if cert_0 else None
            row_u0["primary_isoform_achieved_min_log2fc"] = pa_lo_0
            row_u0["primary_isoform_achieved_max_log2fc"] = pa_hi_0
            row_u0["primary_isoform_sign_status"] = p_ss_0
            row_u0["primary_isoform_candidate_1_5x_status"] = p_c15_0

        if tf_cascade_eta > 0.0:
            tf_net_m = _ec.get_tf_coregulation_model(db_path, conn=conn, exclude_lineage_specific_edges=True)
            if tf_net_m is not None:
                row_by_g_0 = {str(rx["Gene_Symbol"]): rx for rx in data_b_rows}
                tf_names_m: list[str] = tf_net_m["tf_names"]
                any_tf_var_0 = any(
                    abs(
                        float((row_by_g_0.get(tf_n) or {}).get("primary_isoform_max_log2fc", 0.0) or 0.0)
                        - float((row_by_g_0.get(tf_n) or {}).get("primary_isoform_min_log2fc", 0.0) or 0.0)
                    )
                    > 1e-12
                    or (
                        tf_n in direct_target_genes
                        and not (
                            (gene_isoform_ratios is not None and tf_n in gene_isoform_ratios)
                            or (utr_isoform_profiles is not None and tf_n in utr_isoform_profiles)
                        )
                        and 0.0 < float((candidate_meta_by_gene.get(tf_n) or {}).get("mean_isoform_ratio", 1.0)) < 1.0 - 1e-6
                        and abs(float((row_by_g_0.get(tf_n) or {}).get("primary_ago2_log2fc", 0.0) or 0.0)) >= 1e-4
                    )
                    for tf_n in tf_names_m
                )
                if any_tf_var_0:
                    s_mult_tf = -1.0 if tf_cascade_control == "sign_flipped" else 1.0
                    w_tf_m = tf_net_m["weights"]
                    den_tf_m = tf_net_m["denom"]
                    g2i_tf_m: dict[str, int] = tf_net_m["gene_to_idx"]
                    drv_ivs: list[tuple[int, float, float, bool]] = []
                    for k_tf, tf_n in enumerate(tf_names_m):
                        tpm_tf = float(baseline_tpm.get(tf_n, 0.0))
                        r_tf = row_by_g_0.get(tf_n)
                        if tpm_tf < 1.5 or r_tf is None:
                            continue
                        fc_lo_t = float(r_tf.get("primary_isoform_min_log2fc", 0.0) or 0.0)
                        fc_hi_t = float(r_tf.get("primary_isoform_max_log2fc", 0.0) or 0.0)
                        if max(abs(fc_lo_t), abs(fc_hi_t)) < 1e-4:
                            continue
                        cert_t = r_tf.get("primary_isoform_outer_min_log2fc") is not None and not bool(phys_cfg["target_depletion"])
                        dt_sh_0 = (
                            max(0.0, min(1.0, float((candidate_meta_by_gene.get(tf_n) or {}).get("mean_isoform_ratio", 1.0))))
                            if tf_n in direct_target_genes
                            else 0.0
                        )
                        if tf_n in direct_target_genes:
                            has_pinned_tf_share = bool(
                                (gene_isoform_ratios is not None and tf_n in gene_isoform_ratios)
                                or (utr_isoform_profiles is not None and tf_n in utr_isoform_profiles)
                            )
                            if not has_pinned_tf_share and (0.0 < dt_sh_0 < 1.0 - 1e-6 or abs(fc_hi_t - fc_lo_t) > 1e-9):
                                sh_lo_0 = 0.0
                                sh_hi_0 = 1.0
                            elif utr_isoform_profiles and tf_n in utr_isoform_profiles and dt_sh_0 < 1.0 - 1e-6:
                                sh_lo_0 = 0.0
                                sh_hi_0 = dt_sh_0
                            else:
                                sh_lo_0 = dt_sh_0
                                sh_hi_0 = dt_sh_0
                        else:
                            sh_lo_0 = 0.0
                            sh_hi_0 = 0.0
                        d_lo_0, d_hi_0 = _ec._bound_continuous_tf_drive_box(fc_lo_t, fc_hi_t, sh_lo_0, sh_hi_0, s_mult_tf)
                        drv_ivs.append((k_tf, d_lo_0, d_hi_0, cert_t))
                    if drv_ivs:
                        tf_coocc_delta_bounds = _ec.vectorized_tf_interval_bounds(
                            drv_ivs,
                            w_tf_m,
                            den_tf_m,
                            g2i_tf_m,
                            baseline_tpm,
                            tf_cascade_eta,
                            use_numpy=_ec.HAS_NUMPY,
                        )

        for row_u0 in data_b_rows:
            g_u0 = str(row_u0["Gene_Symbol"])
            if g_u0 in tf_coocc_delta_bounds:
                c_lo_u, c_hi_u, c_cert_u = tf_coocc_delta_bounds[g_u0]
                p_lo_u = float(row_u0["primary_isoform_min_log2fc"])
                p_hi_u = float(row_u0["primary_isoform_max_log2fc"])
                p_cert_u = row_u0.get("primary_isoform_outer_min_log2fc") is not None
                tot_lo_u = min(float(row_u0["isoform_min_log2fc"]), p_lo_u + c_lo_u)
                tot_hi_u = max(float(row_u0["isoform_max_log2fc"]), p_hi_u + c_hi_u)
                tot_cert_u = bool(p_cert_u and c_cert_u)
                row_u0["isoform_min_log2fc"] = round(tot_lo_u, 6)
                row_u0["isoform_max_log2fc"] = round(tot_hi_u, 6)
                row_u0["isoform_outer_min_log2fc"] = round(tot_lo_u, 6) if tot_cert_u else None
                row_u0["isoform_outer_max_log2fc"] = round(tot_hi_u, 6) if tot_cert_u else None
                ss_u, c15_u = _classify_sign_and_15_from_interval(
                    tot_lo_u,
                    tot_hi_u,
                    certified=tot_cert_u,
                    verified_flip=(row_u0.get("isoform_sign_status") == "sign_flip_confirmed"),
                )
                row_u0["isoform_sign_status"] = ss_u
                row_u0["isoform_direction_robust"] = True if ss_u == "sign_flip_excluded" else (False if ss_u == "sign_flip_confirmed" else "indeterminate")
                row_u0["isoform_candidate_1_5x_status"] = c15_u
                row_u0["isoform_threshold_1_5x_robust"] = (
                    True if c15_u in {"robustly_included_1_5x", "robustly_excluded_1_5x"} else (False if c15_u == "threshold_1_5x_flip_confirmed" else "indeterminate")
                )
            row_u0["utr_only_min_log2fc"] = row_u0.get("isoform_min_log2fc")
            row_u0["utr_only_max_log2fc"] = row_u0.get("isoform_max_log2fc")
            row_u0["utr_only_sign_status"] = row_u0.get("isoform_sign_status")
            row_u0["utr_only_direction_robust"] = row_u0.get("isoform_direction_robust")
            row_u0["utr_only_candidate_1_5x_status"] = row_u0.get("isoform_candidate_1_5x_status")
            row_u0["utr_only_threshold_1_5x_robust"] = row_u0.get("isoform_threshold_1_5x_robust")
            row_u0["utr_only_bound_guarantee"] = row_u0.get("isoform_bound_guarantee")
            row_u0["utr_only_enclosure_certified"] = bool(row_u0.get("isoform_outer_min_log2fc") is not None)
            row_u0["affinity_min_log2fc"] = row_u0.get("isoform_min_log2fc")
            row_u0["affinity_max_log2fc"] = row_u0.get("isoform_max_log2fc")

        # Priority 1 (v1.18.0): Joint `(UTR share, physical MRE affinity)` bounds propagating BOTH Stage-1 primary MRE
        # (`primary_isoform_*`) AND Stage-2 TF cascade (`isoform_*` matching `log2_fold_change`), canonical 6-part site keys,
        # TF-coupled Cartesian enumeration, and strict public-override replay verification (`<= 1e-8`, 0 sign/1.5x mismatches).
        aff_corr_mode_pert = str(payload.get("affinityCorrelationMode") or "independent_per_site").strip().lower()
        pert_site_vars: list[dict[str, Any]] = []
        pert_aff_disc_genes: set[str] = set()
        if utr_isoform_profiles and eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES:
            active_owner_tags_p: set[str] = set()
            guide_fams_by_act_p: dict[str, tuple[str, ...]] = {}
            has_g_sites_p = bool(_pinned_bundle.get("has_guide_sites"))
            by_g_map_p = _pinned_bundle.get("by_guide") or {}
            all_act_guides_p = sorted(
                set(base_weights.keys()) | set(variant_weights.keys()) | set((post_fixed_loaded_risc or {}).keys())
            )
            for m_act_p in all_act_guides_p:
                fams_act_p = tuple(_ec.target_families_for_mirna(conn, m_act_p))
                if has_g_sites_p and m_act_p in by_g_map_p:
                    active_owner_tags_p.add(f"guide:{m_act_p}")
                    guide_fams_by_act_p[f"guide:{m_act_p}"] = tuple(f"fam:{fk_p}" for fk_p in fams_act_p)
                else:
                    for fk_act_p in fams_act_p:
                        active_owner_tags_p.add(f"fam:{fk_act_p}")
            shared_cal_groups_p: dict[str, dict[str, Any]] = {}
            for gn_ad, prof_ad in sorted(utr_isoform_profiles.items()):
                if float(baseline_tpm.get(gn_ad, 0.0)) <= 0.0:
                    continue
                for e_ad in (prof_ad or ()):
                    tx_cls_ad = str(e_ad.get("transcriptId") or "").strip()
                    src_ids_ad = [str(s) for s in (e_ad.get("sourceTranscriptIds") or ()) if str(s).strip()]
                    seq_sha_ad = str(e_ad.get("utrSequenceSha256") or "").strip().lower()
                    tx_aliases_ad = (
                        ([f"seqsha256:{seq_sha_ad[:16]}", f"sha256:{seq_sha_ad}"] if seq_sha_ad else [])
                        + src_ids_ad
                        + [str(b) for b in (e_ad.get("unambiguousSourceTranscriptBases") or ()) if str(b).strip()]
                    )
                    tx_tok_ad = src_ids_ad[0] if src_ids_ad else (f"seqsha256:{seq_sha_ad[:16]}" if seq_sha_ad else tx_cls_ad)
                    phys_ow_ad = e_ad.get("verifiedPhysicalDbSitesByOwner") or {}
                    covered_guide_coords_ad: dict[str, set[tuple[int, int]]] = {}
                    for g_ow_k, f_tags_k in guide_fams_by_act_p.items():
                        g_cs_k = {(int(rx["utrStart"]), int(rx["utrEnd"])) for rx in phys_ow_ad.get(g_ow_k, ())}
                        for ft_k in f_tags_k:
                            covered_guide_coords_ad.setdefault(ft_k, set()).update(g_cs_k)
                    for ow_ad, p_list_ad in sorted(phys_ow_ad.items()):
                        is_direct_active_ow = (not active_owner_tags_p) or (ow_ad in active_owner_tags_p)
                        is_supp_fam_ow = ow_ad in covered_guide_coords_ad
                        if not is_direct_active_ow and not is_supp_fam_ow:
                            continue
                        for pr_ad in p_list_ad:
                            if not is_direct_active_ow and (int(pr_ad["utrStart"]), int(pr_ad["utrEnd"])) in covered_guide_coords_ad.get(ow_ad, set()):
                                continue
                            if not bool(pr_ad.get("affinityDiscrepancy")):
                                continue
                            us_ad = int(pr_ad["utrStart"])
                            ue_ad = int(pr_ad["utrEnd"])
                            if _ec._lookup_site_affinity_override(
                                user_site_aff_overrides,
                                str(gn_ad),
                                tx_cls_ad,
                                str(ow_ad),
                                "",
                                us_ad,
                                ue_ad,
                                tx_aliases=tx_aliases_ad,
                            ) is not None:
                                continue
                            pert_aff_disc_genes.add(str(gn_ad))
                            ev_list_ad = list(pr_ad.get("independentAffinityEvidence") or [])
                            cands_ad = [
                                (
                                    float(ev_x["kaRel"]),
                                    float(ev_x["contextScore"]),
                                    ev_x.get("predictedLnKd"),
                                    str(ev_x.get("affinitySource") or ""),
                                )
                                for ev_x in ev_list_ad
                            ]
                            if len(cands_ad) < 2:
                                cands_ad = [
                                    (float(pr_ad["minKaRel"]), float(pr_ad["maxContextScore"]), pr_ad.get("maxLnKd"), "min_bound"),
                                    (float(pr_ad["maxKaRel"]), float(pr_ad["minContextScore"]), pr_ad.get("minLnKd"), "max_bound"),
                                ]
                            cands_ad.sort(key=lambda t_c: t_c[0])
                            sk_ad: SiteAffinityOverrideKey = (
                                str(gn_ad),
                                str(tx_tok_ad or "*"),
                                _ec._normalize_site_override_owner(ow_ad),
                                "utr_1based",
                                us_ad,
                                ue_ad,
                            )
                            if aff_corr_mode_pert == "shared_across_common_prefix":
                                phys_var_key_p: tuple[Any, ...] = (str(gn_ad), _ec._normalize_site_override_owner(ow_ad), us_ad, ue_ad)
                            else:
                                phys_var_key_p = (
                                    str(gn_ad),
                                    str(tx_cls_ad or tx_tok_ad or "*"),
                                    _ec._normalize_site_override_owner(ow_ad),
                                    "utr_1based",
                                    us_ad,
                                    ue_ad,
                                )
                            cal_grp_ad = next(
                                (str(ev_x.get("affinitySource")) for ev_x in ev_list_ad if str(ev_x.get("affinitySource") or "").startswith("shared_cal:")),
                                None,
                            )
                            if aff_corr_mode_pert == "shared_global_calibration":
                                cal_grp_ad = "shared_cal:__global__"
                            if cal_grp_ad:
                                grp_e = shared_cal_groups_p.setdefault(
                                    cal_grp_ad,
                                    {"varId": cal_grp_ad, "genes": set(), "sites": [], "isContinuous": bool(pr_ad.get("continuousAffinityInterval"))},
                                )
                                grp_e["genes"].add(str(gn_ad))
                                grp_e["sites"].append((sk_ad, cands_ad, str(ow_ad)))
                            else:
                                existing_pv_p = next(
                                    (vx_p for vx_p in pert_site_vars if vx_p.get("physKey") == phys_var_key_p),
                                    None,
                                )
                                if existing_pv_p is not None:
                                    existing_pv_p["sites"].append((sk_ad, cands_ad, str(ow_ad)))
                                else:
                                    pert_site_vars.append(
                                        {
                                            "varId": _ec._format_canonical_site_override_key(sk_ad),
                                            "physKey": phys_var_key_p,
                                            "genes": {str(gn_ad)},
                                            "sites": [(sk_ad, cands_ad, str(ow_ad))],
                                            "isContinuous": bool(pr_ad.get("continuousAffinityInterval")) or (aff_corr_mode_pert == "continuous_interval"),
                                        }
                                    )
            pert_site_vars.extend(shared_cal_groups_p.values())

        def _serialize_pert_ov_map(
            ov_map_in: dict[Any, tuple[float, float | None]],
        ) -> dict[str, dict[str, Any]]:
            merged_ov_p = {**(user_site_aff_overrides or {}), **ov_map_in}
            return _ec._serialize_site_affinity_overrides(merged_ov_p) or {}

        def _serialize_pert_utr_profiles(
            prof_p_in: dict[str, list[dict[str, Any]]] | None,
        ) -> dict[str, list[dict[str, Any]]] | None:
            if not prof_p_in:
                return None
            out_up: dict[str, list[dict[str, Any]]] = {}
            for gn_up, elist_up in sorted(prof_p_in.items()):
                rows_up: list[dict[str, Any]] = []
                for e_up in (elist_up or ()):
                    src_ids_up = e_up.get("sourceTranscriptIds") or ()
                    tx_lbl_up = str(src_ids_up[0]) if src_ids_up else str(e_up.get("transcriptId") or "")
                    rec_up: dict[str, Any] = {
                        "transcriptId": tx_lbl_up,
                        "sequenceClassId": str(e_up.get("transcriptId") or ""),
                        "utrLengthNt": int(e_up.get("utrLengthNt") or 0),
                        "expressionShare": float(e_up.get("expressionShare") or 0.0),
                        "isoformType": str(e_up.get("isoformType") or "ale"),
                    }
                    if e_up.get("utrSequenceSha256"):
                        rec_up["utrSequenceSha256"] = str(e_up["utrSequenceSha256"])
                    rows_up.append(rec_up)
                if rows_up:
                    out_up[gn_up] = rows_up
            return out_up or None

        pert_aff_bounds_by_gene: dict[str, tuple[float, float]] = {}
        pert_primary_aff_bounds_by_gene: dict[str, tuple[float, float]] = {}
        affinity_assumption_dependent_genes: list[str] = []
        affinity_undetermined_genes: list[str] = []
        joint_witnesses_by_gene: dict[str, dict[str, Any]] = {}
        pert_aff_certified = True
        pert_aff_witness_verified = True
        pert_unknown_utr_genes = sorted(
            gn_pu
            for gn_pu, m_pu in pert_utr_consolidation_meta.items()
            if m_pu.get("shareStatus") == "unknown_shares_admissible_range" and float(baseline_tpm.get(gn_pu, 0.0)) > 0.0
        )
        if pert_site_vars or pert_unknown_utr_genes:
            import itertools as _it_p_aff

            def _eval_pert_aff_assignment(
                ov_map_p: dict[Any, tuple[float, float | None]],
                utr_prof_p: dict[str, list[dict[str, Any]]] | None = utr_isoform_profiles,
                *,
                inherit_user_aff: bool = True,
            ) -> tuple[dict[str, float], dict[str, float]]:
                if inherit_user_aff:
                    eff_ov_m_p = {**(user_site_aff_overrides or {}), **ov_map_p} if (user_site_aff_overrides or ov_map_p) else None
                else:
                    eff_ov_m_p = dict(ov_map_p) if ov_map_p else None
                sim_a_af = _ec.simulate_expression_profile(
                    conn,
                    profile_id=int(state["profileId"]),
                    input_type=str(state["inputType"]),
                    mirna_weights=base_weights,
                    matching_mode=eff_matching_mode,
                    max_mirna_molecules=eff_max_mirna,
                    max_mrna_molecules=eff_max_mrna,
                    active_mirna_fraction=active_fraction,
                    observed_cellular_occupancy_measured=cellular_occ_obs_s2,
                    repression_strength=repression_strength,
                    repression_mode=repression_mode,
                    rank_coupling_beta=rank_coupling_beta,
                    ago2_pool_mode=ago2_pool_mode,
                    seed=int(state["randomSeed"]),
                    baseline_tpm=baseline_tpm,
                    raw_mirna_weights=raw_base_weights,
                    continuous_survival_formula=continuous_survival_formula,
                    coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                    is_baseline_state=True,
                    close_site_interaction_mode=close_site_interaction_mode,
                    steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                    unindexed_guide_background_sink=unindexed_guide_bg_sink,
                    unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_prof_p,
                    site_isoform_ratios=site_isoform_ratios,
                    base_mirna_weight_sum=base_mirna_weight_sum,
                    site_overlap_mode=site_overlap_mode,
                    post_binding_efficacy_mode=post_binding_efficacy_mode,
                    masked_target_mirnas=masked_target_mirnas,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=eff_ov_m_p,
                    include_match_rows=False,
                    point_prediction_only=True,
                    apo_ago2_turnover_ratio=apo_turn_s2,
                    cds_decoy_demand_fraction=cds_decoy_s2,
                    nonconserved_seed_sponge_fraction=seed_sponge_s2,
                    precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                    tissue_code=str(state.get("tissue") or "") or None,
                    local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                    cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                )
                _, corr_af, da_af, _ = _ec.compute_correction_and_data_a(sim_a_af["expression_rows"])
                sim_b_af = _ec.simulate_expression_profile(
                    conn,
                    profile_id=int(state["profileId"]),
                    input_type=str(state["inputType"]),
                    mirna_weights=variant_weights,
                    matching_mode=eff_matching_mode,
                    max_mirna_molecules=eff_max_mirna,
                    max_mrna_molecules=eff_max_mrna,
                    active_mirna_fraction=eff_active_fraction_b,
                    observed_cellular_occupancy_measured=eff_occ_obs_b,
                    repression_strength=repression_strength,
                    repression_mode=repression_mode,
                    rank_coupling_beta=rank_coupling_beta,
                    ago2_pool_mode=ago2_pool_mode,
                    seed=int(state["randomSeed"]),
                    baseline_tpm=baseline_tpm,
                    raw_mirna_weights=raw_base_weights,
                    target_accessible_fractions=target_accessible_fractions,
                    continuous_survival_formula=continuous_survival_formula,
                    coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                    baseline_subpop_calibration_by_gene=sim_a_af.get("baseline_subpop_calibration_by_gene"),
                    close_site_interaction_mode=close_site_interaction_mode,
                    steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                    unindexed_guide_background_sink=unindexed_guide_bg_sink,
                    unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_prof_p,
                    site_isoform_ratios=site_isoform_ratios,
                    base_mirna_weight_sum=base_mirna_weight_sum,
                    site_overlap_mode=site_overlap_mode,
                    fixed_loaded_risc_by_mirna=post_fixed_loaded_risc,
                    post_binding_efficacy_mode=post_binding_efficacy_mode,
                    masked_target_mirnas=masked_target_mirnas,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=eff_ov_m_p,
                    include_match_rows=False,
                    point_prediction_only=True,
                    apo_ago2_turnover_ratio=apo_turn_s2,
                    cds_decoy_demand_fraction=cds_decoy_s2,
                    nonconserved_seed_sponge_fraction=seed_sponge_s2,
                    precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                    tissue_code=str(state.get("tissue") or "") or None,
                    local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                    cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                )
                s1_af, _, _, _ = _ec.apply_correction_for_data_b(
                    sim_b_af["expression_rows"],
                    corr_af,
                    da_af,
                    matched_data_a=sim_a_af["matched_counts_by_gene"],
                    corrected_virtual_mrna_a=float(sim_a_af["summary"]["correctedVirtualMrnaMolecules"]),
                    repression_data_a=sim_a_af["repression_sums_by_gene"],
                )
                primary_af: dict[str, float] = {}
                for r_af in s1_af:
                    g_s1 = str(r_af["Gene_Symbol"])
                    raw_v_af = r_af["log2_fold_change"]
                    if isinstance(raw_v_af, (int, float)) and math.isfinite(float(raw_v_af)):
                        primary_af[g_s1] = float(raw_v_af)
                    elif raw_v_af == "inf":
                        primary_af[g_s1] = 8.0
                    elif raw_v_af == "-inf":
                        primary_af[g_s1] = -8.0
                    else:
                        primary_af[g_s1] = 0.0
                if tf_cascade_eta > 0.0:
                    if utr_prof_p is utr_isoform_profiles:
                        dt_af = direct_target_genes
                        dt_sh_af: dict[str, float] = {
                            g_ds: max(0.0, min(1.0, float((candidate_meta_by_gene.get(g_ds) or {}).get("mean_isoform_ratio", 1.0))))
                            for g_ds in direct_target_genes
                        }
                    else:
                        dt_af = set()
                        dt_sh_af = {}
                        for pm_af in perturbed_members:
                            for cand_af in _ec.load_candidates(
                                conn,
                                pm_af,
                                gene_ranks,
                                gene_isoform_ratios=gene_isoform_ratios,
                                utr_isoform_profiles=utr_prof_p,
                                site_isoform_ratios=site_isoform_ratios,
                                masked_site_keys=masked_site_keys,
                                physical_site_affinity_overrides=eff_ov_m_p,
                            ):
                                dt_af.add(cand_af.gene_symbol)
                                prev_sh_af = dt_sh_af.get(cand_af.gene_symbol, 0.0)
                                if float(cand_af.mean_isoform_ratio) > prev_sh_af:
                                    dt_sh_af[cand_af.gene_symbol] = float(cand_af.mean_isoform_ratio)
                    casc_af, _, _ = _ec.propagate_tf_cascade(
                        db_path,
                        primary_af,
                        baseline_tpm,
                        dt_af,
                        tf_cascade_eta,
                        tf_control_mode=tf_cascade_control,
                        direct_target_shares=dt_sh_af,
                        conn=conn,
                    )
                    if casc_af:
                        total_af = {}
                        for g_af, p_v in primary_af.items():
                            tot_v = p_v + float(casc_af.get(g_af, 0.0))
                            total_af[g_af] = 0.0 if abs(tot_v) <= 1e-9 else round(tot_v, 8)
                    else:
                        total_af = dict(primary_af)
                else:
                    total_af = dict(primary_af)
                return primary_af, total_af

            pert_replay_cache: dict[str, tuple[dict[str, float], dict[str, float]]] = {}

            def _replay_pert_from_public_overrides(repro_ov_p: dict[str, Any]) -> tuple[dict[str, float], dict[str, float]]:
                # Round-trip through JSON text so replay strictly tests public JSON payload serialization!
                ck_p = json.dumps(repro_ov_p, sort_keys=True)
                if ck_p in pert_replay_cache:
                    return pert_replay_cache[ck_p]
                decoded_ov_p = json.loads(ck_p)
                parsed_aff_pub = (
                    _ec.parse_site_affinity_overrides(decoded_ov_p.get("siteAffinityOverrides"))
                    if decoded_ov_p.get("siteAffinityOverrides")
                    else {}
                )
                rebuilt_utr_pub = utr_isoform_profiles
                if decoded_ov_p.get("utrIsoformProfiles"):
                    parsed_utr_pub = _ec.parse_utr_isoform_profiles(decoded_ov_p["utrIsoformProfiles"])
                    if parsed_pert_utr_seqs:
                        _, rebuilt_utr_pub, rebuilt_meta_pub = _ec.consolidate_gene_utr_sequence_isoforms(
                            [dict(x) for x in parsed_pert_utr_seqs],
                            utr_isoform_profiles=parsed_utr_pub,
                            gene_isoform_ratios=gene_isoform_ratios,
                        )
                        if rebuilt_utr_pub:
                            _ec._annotate_verified_db_sites_on_utr_profiles(
                                conn,
                                _pinned_bundle,
                                rebuilt_utr_pub,
                                rebuilt_meta_pub,
                            )
                    else:
                        rebuilt_utr_pub = _ec._merge_utr_isoform_profiles_preserving_sequences(
                            utr_isoform_profiles,
                            parsed_utr_pub,
                            gene_isoform_ratios=gene_isoform_ratios,
                        )
                res_pub = _eval_pert_aff_assignment(parsed_aff_pub or {}, rebuilt_utr_pub, inherit_user_aff=False)
                pert_replay_cache[ck_p] = res_pub
                return res_pub

            any_cont_p = any(bool(v["isContinuous"]) for v in pert_site_vars)
            prod_p = 1
            for v_p in pert_site_vars:
                n_c_v = max(len(c_l) for _, c_l, _ in v_p["sites"])
                prod_p *= max(2, n_c_v)
            is_coupled_p = eff_matching_mode in {"continuous_langmuir", "target_depletion_only"}

            tf_net_names_p: set[str] = set()
            if tf_cascade_eta > 0.0:
                tf_m_p = _ec.get_tf_coregulation_model(db_path, conn=conn, exclude_lineage_specific_edges=True)
                tf_net_names_p = set(tf_m_p["tf_names"]) if tf_m_p is not None else set(HUMAN_TF_REGULATORS)

            def _mre_site_burden_for_entry(e_u: dict[str, Any]) -> tuple[int, int]:
                phys_m = e_u.get("verifiedPhysicalDbSitesByOwner")
                if isinstance(phys_m, dict):
                    cnt_s = sum(len(v_s) for v_s in phys_m.values() if isinstance(v_s, (list, tuple)))
                else:
                    cnt_s = len(e_u.get("verifiedDbSiteCoords") or ())
                return cnt_s, int(e_u.get("utrLengthNt") or len(str(e_u.get("sequence") or "")))

            # Partition variables: when TF cascade is active (`tf_cascade_eta > 0`), any TF regulator's site/UTR variable
            # globally couples to downstream targets even under `loading_competition_only` / `no_competition`!
            global_shared_vars_p = [
                v_p
                for v_p in pert_site_vars
                if len(v_p["genes"]) > 1 or (tf_cascade_eta > 0.0 and bool(v_p["genes"] & tf_net_names_p))
            ]
            global_shared_utr_genes_p = [
                gn_pu for gn_pu in pert_unknown_utr_genes if (tf_cascade_eta > 0.0 and gn_pu in tf_net_names_p)
            ]
            local_vars_by_gene_p: dict[str, list[dict[str, Any]]] = {}
            for v_p in pert_site_vars:
                if v_p in global_shared_vars_p:
                    continue
                if len(v_p["genes"]) == 1:
                    gn_only = next(iter(v_p["genes"]))
                    local_vars_by_gene_p.setdefault(gn_only, []).append(v_p)

            pert_aff_certified_by_gene: dict[str, bool] = {}
            pert_aff_guar_by_gene: dict[str, str] = {}
            trial_records_p: list[
                tuple[dict[Any, tuple[float, float | None]], dict[str, list[dict[str, Any]]] | None, dict[str, float], dict[str, float]]
            ] = []

            if not is_coupled_p:
                shared_cont_p = any(bool(v["isContinuous"]) for v in global_shared_vars_p)
                shared_prod_p = 1
                for v_sh in global_shared_vars_p:
                    shared_prod_p *= max(2, max(len(c_l) for _, c_l, _ in v_sh["sites"]))
                for gn_tf_u in global_shared_utr_genes_p:
                    shared_prod_p *= max(1, len((utr_isoform_profiles or {}).get(gn_tf_u) or ()))
                shared_states_p: list[tuple[dict[Any, tuple[float, float | None]], dict[str, list[dict[str, Any]]]]] = [({}, {})]
                shared_exact_ok_p = bool(not shared_cont_p and shared_prod_p <= 16)
                if (global_shared_vars_p or global_shared_utr_genes_p) and shared_exact_ok_p:
                    sh_aff_list: list[dict[Any, tuple[float, float | None]]] = [{}]
                    if global_shared_vars_p:
                        sh_aff_list = []
                        sh_ranges = [range(max(len(c_l) for _, c_l, _ in v_sh["sites"])) for v_sh in global_shared_vars_p]
                        for sh_tup in _it_p_aff.product(*sh_ranges):
                            sh_ov: dict[Any, tuple[float, float | None]] = {}
                            for v_sh, ch_sh in zip(global_shared_vars_p, sh_tup):
                                for sk_s, c_l, _ in v_sh["sites"]:
                                    c_sel = c_l[min(ch_sh, len(c_l) - 1)]
                                    sh_ov[sk_s] = (c_sel[0], c_sel[1])
                            sh_aff_list.append(sh_ov)
                    sh_utr_list: list[dict[str, list[dict[str, Any]]]] = [{}]
                    if global_shared_utr_genes_p and utr_isoform_profiles:
                        sh_utr_list = []
                        per_tf_utr_opts: list[list[tuple[str, list[dict[str, Any]]]]] = []
                        for gn_tf_u in global_shared_utr_genes_p:
                            base_tf_u = utr_isoform_profiles.get(gn_tf_u) or []
                            u_sc_tf = (
                                max(0.0, min(1.0, float(gene_isoform_ratios[gn_tf_u])))
                                if (gene_isoform_ratios is not None and gn_tf_u in gene_isoform_ratios)
                                else 1.0
                            )
                            opts_tf: list[tuple[str, list[dict[str, Any]]]] = []
                            for v_idx_tf in range(len(base_tf_u)):
                                cp_tf = [dict(x_u) for x_u in base_tf_u]
                                for j_tf, e_tf in enumerate(cp_tf):
                                    e_tf["expressionShare"] = u_sc_tf if j_tf == v_idx_tf else 0.0
                                opts_tf.append((gn_tf_u, cp_tf))
                            if len(base_tf_u) == 2 and len(global_shared_utr_genes_p) == 1 and len(sh_aff_list) <= 4:
                                for frac_int_tf in (0.85, 0.50, 0.15):
                                    cp_tf_i = [dict(x_u) for x_u in base_tf_u]
                                    cp_tf_i[0]["expressionShare"] = round(u_sc_tf * frac_int_tf, 6)
                                    cp_tf_i[1]["expressionShare"] = round(u_sc_tf * (1.0 - frac_int_tf), 6)
                                    opts_tf.append((gn_tf_u, cp_tf_i))
                            elif 3 <= len(base_tf_u) <= 4 and len(global_shared_utr_genes_p) == 1 and len(sh_aff_list) <= 2:
                                for ia_tf in range(len(base_tf_u)):
                                    for ib_tf in range(ia_tf + 1, len(base_tf_u)):
                                        cp_tf_e = [dict(x_u) for x_u in base_tf_u]
                                        for j_tf, e_tf in enumerate(cp_tf_e):
                                            e_tf["expressionShare"] = (
                                                round(0.5 * u_sc_tf, 6) if j_tf in {ia_tf, ib_tf} else 0.0
                                            )
                                        opts_tf.append((gn_tf_u, cp_tf_e))
                            per_tf_utr_opts.append(opts_tf)
                        for u_tup_tf in _it_p_aff.product(*per_tf_utr_opts):
                            sh_utr_list.append({gn_k: cp_v for gn_k, cp_v in u_tup_tf})
                    shared_states_p = [(a_s, u_s) for u_s in sh_utr_list for a_s in sh_aff_list]
                elif global_shared_vars_p or global_shared_utr_genes_p:
                    shared_states_p = []
                    sh_aff_exts_p: list[dict[Any, tuple[float, float | None]]] = [{}]
                    if global_shared_vars_p:
                        sh_aff_exts_p = [
                            {sk_s: (c_l[idx_sh_e][0], c_l[idx_sh_e][1]) for v_sh in global_shared_vars_p for sk_s, c_l, _ in v_sh["sites"]}
                            for idx_sh_e in (0, -1)
                        ]
                    sh_utr_exts_p: list[dict[str, list[dict[str, Any]]]] = [{}]
                    if global_shared_utr_genes_p and utr_isoform_profiles:
                        sh_utr_exts_p = []
                        for pick_max_mre in (False, True):
                            u_joint_tf: dict[str, list[dict[str, Any]]] = {}
                            for gn_tf_u in global_shared_utr_genes_p:
                                base_tf_u = utr_isoform_profiles.get(gn_tf_u) or []
                                if not base_tf_u:
                                    continue
                                u_sc_tf = (
                                    max(0.0, min(1.0, float(gene_isoform_ratios[gn_tf_u])))
                                    if (gene_isoform_ratios is not None and gn_tf_u in gene_isoform_ratios)
                                    else 1.0
                                )
                                sel_idx_tf = (
                                    max(range(len(base_tf_u)), key=lambda idx_e: _mre_site_burden_for_entry(base_tf_u[idx_e]))
                                    if pick_max_mre
                                    else min(range(len(base_tf_u)), key=lambda idx_e: _mre_site_burden_for_entry(base_tf_u[idx_e]))
                                )
                                cp_tf = [dict(x_u) for x_u in base_tf_u]
                                for j_tf, e_tf in enumerate(cp_tf):
                                    e_tf["expressionShare"] = u_sc_tf if j_tf == sel_idx_tf else 0.0
                                u_joint_tf[gn_tf_u] = cp_tf
                            sh_utr_exts_p.append(u_joint_tf)
                        for gn_tf_u in global_shared_utr_genes_p[:6]:
                            base_tf_u = utr_isoform_profiles.get(gn_tf_u) or []
                            u_sc_tf = (
                                max(0.0, min(1.0, float(gene_isoform_ratios[gn_tf_u])))
                                if (gene_isoform_ratios is not None and gn_tf_u in gene_isoform_ratios)
                                else 1.0
                            )
                            for v_idx_tf in range(len(base_tf_u)):
                                cp_tf = [dict(x_u) for x_u in base_tf_u]
                                for j_tf, e_tf in enumerate(cp_tf):
                                    e_tf["expressionShare"] = u_sc_tf if j_tf == v_idx_tf else 0.0
                                sh_utr_exts_p.append({gn_tf_u: cp_tf})
                    for a_ext_s in sh_aff_exts_p:
                        for u_ext_s in sh_utr_exts_p[:8]:
                            shared_states_p.append((a_ext_s, u_ext_s))

                local_states_by_gene: dict[str, list[tuple[dict[Any, tuple[float, float | None]], list[dict[str, Any]] | None]]] = {}
                target_genes_unc = sorted(
                    (pert_aff_disc_genes | set(pert_unknown_utr_genes)) - set(global_shared_utr_genes_p)
                )
                for gn_u in target_genes_unc:
                    l_vars_g = local_vars_by_gene_p.get(gn_u) or []
                    cont_g = (not shared_exact_ok_p) or any(bool(v_l["isContinuous"]) for v_l in l_vars_g)
                    prod_aff_g = 1
                    for v_l in l_vars_g:
                        prod_aff_g *= max(2, max(len(c_l) for _, c_l, _ in v_l["sites"]))
                    utr_choices_g: list[list[dict[str, Any]] | None] = [None]
                    if gn_u in pert_unknown_utr_genes and gn_u not in global_shared_utr_genes_p and utr_isoform_profiles and utr_isoform_profiles.get(gn_u):
                        base_u_g = utr_isoform_profiles[gn_u]
                        u_sc_g = (
                            max(0.0, min(1.0, float(gene_isoform_ratios[gn_u])))
                            if (gene_isoform_ratios is not None and gn_u in gene_isoform_ratios)
                            else 1.0
                        )
                        utr_choices_g = []
                        for v_idx_u in range(len(base_u_g)):
                            u_copy_g = [dict(x_u) for x_u in base_u_g]
                            for j_u, e_u in enumerate(u_copy_g):
                                e_u["expressionShare"] = u_sc_g if j_u == v_idx_u else 0.0
                            utr_choices_g.append(u_copy_g)
                    tot_states_g = shared_prod_p * prod_aff_g * max(1, len(utr_choices_g))
                    if (not cont_g) and tot_states_g <= 64:
                        pert_aff_certified_by_gene[gn_u] = True
                        pert_aff_guar_by_gene[gn_u] = (
                            "exact_joint_utr_and_affinity_cartesian"
                            if (gn_u in pert_unknown_utr_genes or bool(global_shared_utr_genes_p))
                            else "exact_uncoupled_per_gene_affinity_cartesian"
                        )
                        aff_combos_g: list[dict[Any, tuple[float, float | None]]] = [{}]
                        if l_vars_g:
                            aff_combos_g = []
                            l_ranges = [range(max(len(c_l) for _, c_l, _ in v_l["sites"])) for v_l in l_vars_g]
                            for l_tup in _it_p_aff.product(*l_ranges):
                                l_ov: dict[Any, tuple[float, float | None]] = {}
                                for v_l, ch_l in zip(l_vars_g, l_tup):
                                    for sk_s, c_l, _ in v_l["sites"]:
                                        c_sel = c_l[min(ch_l, len(c_l) - 1)]
                                        l_ov[sk_s] = (c_sel[0], c_sel[1])
                                aff_combos_g.append(l_ov)
                        local_states_by_gene[gn_u] = [
                            (a_c_g, u_c_g) for u_c_g in utr_choices_g for a_c_g in aff_combos_g
                        ]
                    else:
                        pert_aff_certified_by_gene[gn_u] = False
                        pert_aff_guar_by_gene[gn_u] = "sampled_joint_utr_and_affinity_range_only"
                        ext_aff_g: list[dict[Any, tuple[float, float | None]]] = []
                        for idx_e_g in (0, -1):
                            ext_aff_g.append(
                                {sk_s: (c_l[idx_e_g][0], c_l[idx_e_g][1]) for v_l in l_vars_g for sk_s, c_l, _ in v_l["sites"]}
                            )
                        local_states_by_gene[gn_u] = [
                            (a_c_g, u_c_g) for u_c_g in utr_choices_g[:4] for a_c_g in (ext_aff_g or [{}])
                        ]

                for gn_sh_g in {g_x for v_sh in global_shared_vars_p for g_x in v_sh["genes"]} | set(global_shared_utr_genes_p):
                    if gn_sh_g not in pert_aff_certified_by_gene:
                        pert_aff_certified_by_gene[gn_sh_g] = shared_exact_ok_p
                        pert_aff_guar_by_gene[gn_sh_g] = (
                            "exact_joint_utr_and_affinity_cartesian"
                            if shared_exact_ok_p
                            else "sampled_joint_utr_and_affinity_range_only"
                        )
                if tf_cascade_eta > 0.0 and (global_shared_vars_p or global_shared_utr_genes_p):
                    for r_ds in data_b_rows:
                        g_ds = str(r_ds["Gene_Symbol"])
                        if g_ds not in pert_aff_certified_by_gene:
                            pert_aff_certified_by_gene[g_ds] = shared_exact_ok_p
                            pert_aff_guar_by_gene[g_ds] = (
                                "exact_joint_utr_and_affinity_cartesian"
                                if shared_exact_ok_p
                                else "sampled_joint_utr_and_affinity_range_only"
                            )

                pert_aff_certified = bool(
                    shared_exact_ok_p and (all(pert_aff_certified_by_gene.values()) if pert_aff_certified_by_gene else True)
                )
                k_mux = max((len(st_l) for st_l in local_states_by_gene.values()), default=1)
                for sh_base_ov, sh_base_utr in shared_states_p:
                    for mux_i in range(k_mux):
                        ov_mux = dict(sh_base_ov)
                        utr_mux = (
                            {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                            if ((pert_unknown_utr_genes or sh_base_utr) and utr_isoform_profiles)
                            else utr_isoform_profiles
                        )
                        if sh_base_utr and utr_mux is not None:
                            for gn_su, u_list_su in sh_base_utr.items():
                                utr_mux[gn_su] = [dict(x_u) for x_u in u_list_su]
                        for gn_u, st_list_g in local_states_by_gene.items():
                            a_sel_g, u_sel_g = st_list_g[mux_i % len(st_list_g)]
                            ov_mux.update(a_sel_g)
                            if u_sel_g is not None and utr_mux is not None:
                                utr_mux[gn_u] = [dict(x_u) for x_u in u_sel_g]
                        if not ov_mux and utr_mux is utr_isoform_profiles:
                            continue
                        pm_res, tm_res = _eval_pert_aff_assignment(ov_mux, utr_mux)
                        trial_records_p.append((ov_mux, utr_mux, pm_res, tm_res))
            else:
                # COUPLED MODES (`continuous_langmuir`, `target_depletion_only`)
                utr_prof_cands_p: list[dict[str, list[dict[str, Any]]] | None] = [utr_isoform_profiles]
                if pert_unknown_utr_genes and utr_isoform_profiles:
                    # Order ALL unknown-UTR genes by biological leverage (TFs -> high-effect direct targets -> expression)
                    # without alphabetical `[:12]` or `[:4]` truncation (`S-06`)!
                    tf_utr_list_c = [g_c for g_c in pert_unknown_utr_genes if g_c in tf_net_names_p]
                    non_tf_utr_list_c = _ec.prioritize_all_genes_without_alpha_truncation(
                        [g_c for g_c in pert_unknown_utr_genes if g_c not in tf_net_names_p],
                        direct_target_genes=direct_target_genes,
                        tf_regulator_genes=tf_net_names_p,
                        baseline_tpm=baseline_tpm,
                    )
                    oat_utr_genes_c = tf_utr_list_c + non_tf_utr_list_c

                    def _set_gene_extreme_exon(
                        prof_dict: dict[str, list[dict[str, Any]]],
                        gn_e: str,
                        pick_max: bool,
                    ) -> None:
                        bl_e = prof_dict.get(gn_e) or []
                        if not bl_e:
                            return
                        u_sc_e = (
                            max(0.0, min(1.0, float(gene_isoform_ratios[gn_e])))
                            if (gene_isoform_ratios is not None and gn_e in gene_isoform_ratios)
                            else 1.0
                        )
                        idx_sel_e = (
                            max(range(len(bl_e)), key=lambda i_e: _mre_site_burden_for_entry(bl_e[i_e]))
                            if pick_max
                            else min(range(len(bl_e)), key=lambda i_e: _mre_site_burden_for_entry(bl_e[i_e]))
                        )
                        for j_e, ent_e in enumerate(bl_e):
                            ent_e["expressionShare"] = u_sc_e if j_e == idx_sel_e else 0.0

                    # Joint coupled corners across all unknown-UTR genes (capturing coupled target-vs-competitor & TF-vs-competitor corners!)
                    if len(pert_unknown_utr_genes) >= 2:
                        for joint_max_flag in (True, False):
                            prof_j_all = {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                            for gn_j in pert_unknown_utr_genes:
                                _set_gene_extreme_exon(prof_j_all, gn_j, joint_max_flag)
                            utr_prof_cands_p.append(prof_j_all)
                        if tf_utr_list_c and non_tf_utr_list_c:
                            for tf_hi_flag in (True, False):
                                prof_tf_anti = {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                                for gn_j in pert_unknown_utr_genes:
                                    _set_gene_extreme_exon(
                                        prof_tf_anti,
                                        gn_j,
                                        tf_hi_flag if gn_j in tf_net_names_p else (not tf_hi_flag),
                                    )
                                utr_prof_cands_p.append(prof_tf_anti)
                        for gn_anti_t in [g_a for g_a in oat_utr_genes_c if g_a in direct_target_genes]:
                            for self_hi_u in (True, False):
                                prof_t_anti = {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                                for gn_j in pert_unknown_utr_genes:
                                    _set_gene_extreme_exon(prof_t_anti, gn_j, self_hi_u if gn_j == gn_anti_t else (not self_hi_u))
                                utr_prof_cands_p.append(prof_t_anti)

                    for gn_pu in oat_utr_genes_c:
                        base_list_pu = utr_isoform_profiles.get(gn_pu) or []
                        u_sc_pu = (
                            max(0.0, min(1.0, float(gene_isoform_ratios[gn_pu])))
                            if (gene_isoform_ratios is not None and gn_pu in gene_isoform_ratios)
                            else 1.0
                        )
                        for v_idx_pu in range(len(base_list_pu)):
                            prof_v_pu = {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                            for j_pu, e_pu in enumerate(prof_v_pu[gn_pu]):
                                e_pu["expressionShare"] = u_sc_pu if j_pu == v_idx_pu else 0.0
                            utr_prof_cands_p.append(prof_v_pu)
                        if tf_cascade_eta > 0.0 and gn_pu in tf_net_names_p:
                            if len(base_list_pu) == 2:
                                for w0_pu in (0.85, 0.50, 0.15):
                                    prof_m_pu = {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                                    prof_m_pu[gn_pu][0]["expressionShare"] = u_sc_pu * w0_pu
                                    prof_m_pu[gn_pu][1]["expressionShare"] = u_sc_pu * (1.0 - w0_pu)
                                    utr_prof_cands_p.append(prof_m_pu)
                            elif len(base_list_pu) >= 3:
                                hi_i_pu = max(range(len(base_list_pu)), key=lambda i_e: _mre_site_burden_for_entry(base_list_pu[i_e]))
                                lo_i_pu = min(range(len(base_list_pu)), key=lambda i_e: _mre_site_burden_for_entry(base_list_pu[i_e]))
                                if hi_i_pu != lo_i_pu:
                                    prof_m3_pu = {k_pu: [dict(x_pu) for x_pu in v_pu] for k_pu, v_pu in utr_isoform_profiles.items()}
                                    for j_pu, e_pu in enumerate(prof_m3_pu[gn_pu]):
                                        e_pu["expressionShare"] = (0.5 * u_sc_pu) if j_pu in {hi_i_pu, lo_i_pu} else 0.0
                                    utr_prof_cands_p.append(prof_m3_pu)

                aff_ov_cands_p: list[dict[Any, tuple[float, float | None]]] = [{}]
                if pert_site_vars:
                    if not any_cont_p and prod_p <= 32:
                        pert_aff_certified = not bool(pert_unknown_utr_genes)
                        idx_ranges_p = [range(max(len(c_l) for _, c_l, _ in v_p["sites"])) for v_p in pert_site_vars]
                        for choice_tup in _it_p_aff.product(*idx_ranges_p):
                            ov_m: dict[Any, tuple[float, float | None]] = {}
                            for v_p, ch_i in zip(pert_site_vars, choice_tup):
                                for sk_s, c_l, _ in v_p["sites"]:
                                    c_sel = c_l[min(ch_i, len(c_l) - 1)]
                                    ov_m[sk_s] = (c_sel[0], c_sel[1])
                            aff_ov_cands_p.append(ov_m)
                    else:
                        pert_aff_certified = False
                        for idx_ext in (0, -1):
                            ov_ext: dict[Any, tuple[float, float | None]] = {
                                sk_s: (c_l[idx_ext][0], c_l[idx_ext][1]) for v_p in pert_site_vars for sk_s, c_l, _ in v_p["sites"]
                            }
                            aff_ov_cands_p.append(ov_ext)
                        ordered_aff_genes = _ec.prioritize_all_genes_without_alpha_truncation(
                            pert_aff_disc_genes,
                            direct_target_genes=direct_target_genes,
                            tf_regulator_genes=tf_net_names_p,
                            baseline_tpm=baseline_tpm,
                        )
                        for gn_t in ordered_aff_genes:
                            l_vars_t = [v_p for v_p in pert_site_vars if gn_t in v_p["genes"] and len(v_p["genes"]) == 1]
                            l_prod_t = 1
                            for v_lt in l_vars_t:
                                l_prod_t *= max(2, max(len(c_l) for _, c_l, _ in v_lt["sites"]))
                            if l_vars_t and l_prod_t <= 8:
                                l_rng_t = [range(max(len(c_l) for _, c_l, _ in v_lt["sites"])) for v_lt in l_vars_t]
                                local_assigns_t = list(_it_p_aff.product(*l_rng_t))
                            else:
                                local_assigns_t = []
                            if local_assigns_t:
                                for comp_hi in (False, True):
                                    for l_tup_t in local_assigns_t:
                                        ov_ap: dict[Any, tuple[float, float | None]] = {}
                                        for v_p in pert_site_vars:
                                            if gn_t not in v_p["genes"]:
                                                for sk_s, c_l, _ in v_p["sites"]:
                                                    c_sel = c_l[-1] if comp_hi else c_l[0]
                                                    ov_ap[sk_s] = (c_sel[0], c_sel[1])
                                        for v_lt, ch_lt in zip(l_vars_t, l_tup_t):
                                            for sk_s, c_l, _ in v_lt["sites"]:
                                                c_sel = c_l[min(ch_lt, len(c_l) - 1)]
                                                ov_ap[sk_s] = (c_sel[0], c_sel[1])
                                        aff_ov_cands_p.append(ov_ap)
                            else:
                                for self_hi in (True, False):
                                    ov_ap = {}
                                    for v_p in pert_site_vars:
                                        pick_hi = self_hi if (gn_t in v_p["genes"]) else (not self_hi)
                                        for sk_s, c_l, _ in v_p["sites"]:
                                            c_sel = c_l[-1] if pick_hi else c_l[0]
                                            ov_ap[sk_s] = (c_sel[0], c_sel[1])
                                    aff_ov_cands_p.append(ov_ap)
                else:
                    pert_aff_certified = not bool(pert_unknown_utr_genes)

                for row_cp in data_b_rows:
                    gc_p = str(row_cp["Gene_Symbol"])
                    pert_aff_certified_by_gene[gc_p] = pert_aff_certified
                    pert_aff_guar_by_gene[gc_p] = (
                        "exact_joint_utr_and_affinity_cartesian"
                        if pert_aff_certified
                        else "sampled_joint_utr_and_affinity_range_only"
                    )

                if len(utr_prof_cands_p) * len(aff_ov_cands_p) <= 48:
                    for u_cand_p in utr_prof_cands_p:
                        for a_cand_p in aff_ov_cands_p:
                            if u_cand_p is utr_isoform_profiles and not a_cand_p:
                                continue
                            pm_c, tm_c = _eval_pert_aff_assignment(a_cand_p, u_cand_p)
                            trial_records_p.append((a_cand_p, u_cand_p, pm_c, tm_c))
                else:
                    pert_aff_certified = False
                    for gc_p in list(pert_aff_certified_by_gene):
                        pert_aff_certified_by_gene[gc_p] = False
                        pert_aff_guar_by_gene[gc_p] = "sampled_joint_utr_and_affinity_range_only"
                    for u_cand_p in utr_prof_cands_p[1:]:
                        pm_c, tm_c = _eval_pert_aff_assignment({}, u_cand_p)
                        trial_records_p.append(({}, u_cand_p, pm_c, tm_c))
                    for a_cand_p in aff_ov_cands_p[1:]:
                        pm_c, tm_c = _eval_pert_aff_assignment(a_cand_p, utr_isoform_profiles)
                        trial_records_p.append((a_cand_p, utr_isoform_profiles, pm_c, tm_c))
                    for u_cand_p in utr_prof_cands_p[1:5]:
                        for a_cand_p in aff_ov_cands_p[1:5]:
                            pm_c, tm_c = _eval_pert_aff_assignment(a_cand_p, u_cand_p)
                            trial_records_p.append((a_cand_p, u_cand_p, pm_c, tm_c))

            pert_utr_encl_ok_global = (not pert_unknown_utr_genes) or (not is_coupled_p)
            has_shared_tf_coupling = bool(tf_cascade_eta > 0.0 and (global_shared_vars_p or global_shared_utr_genes_p))
            tf_box_outer_delta_by_gene: dict[str, tuple[float, float]] = {}
            if tf_cascade_eta > 0.0 and (pert_unknown_utr_genes or pert_aff_disc_genes or direct_target_genes) and tf_m_p is not None:
                s_mult_box = -1.0 if tf_cascade_control == "sign_flipped" else 1.0
                tf_names_box: list[str] = tf_m_p["tf_names"]
                w_tf_box = tf_m_p["weights"]
                den_tf_box = tf_m_p["denom"]
                g2i_tf_box: dict[str, int] = tf_m_p["gene_to_idx"]
                mid_prim_by_g_box = {str(rx["Gene_Symbol"]): float(rx.get("primary_ago2_log2fc") or 0.0) for rx in data_b_rows}
                row_by_g_box = {str(rx["Gene_Symbol"]): rx for rx in data_b_rows}
                box_drv_ivs: list[tuple[int, float, float]] = []
                for k_tb, tf_nb in enumerate(tf_names_box):
                    tpm_tb = float(baseline_tpm.get(tf_nb, 0.0))
                    if tpm_tb < 1.5:
                        continue
                    r_tb_s1 = row_by_g_box.get(tf_nb) or {}
                    prim_vals_tb = [
                        mid_prim_by_g_box.get(tf_nb, 0.0),
                        float(r_tb_s1.get("primary_isoform_min_log2fc", mid_prim_by_g_box.get(tf_nb, 0.0)) or 0.0),
                        float(r_tb_s1.get("primary_isoform_max_log2fc", mid_prim_by_g_box.get(tf_nb, 0.0)) or 0.0),
                    ] + [
                        float(pm_p.get(tf_nb, mid_prim_by_g_box.get(tf_nb, 0.0))) for _, _, pm_p, _ in trial_records_p
                    ]
                    fc_lo_tb, fc_hi_tb = min(prim_vals_tb), max(prim_vals_tb)
                    if max(abs(fc_lo_tb), abs(fc_hi_tb)) <= 1e-4:
                        continue
                    if tf_nb in pert_unknown_utr_genes:
                        u_max_tb = (
                            max(0.0, min(1.0, float(gene_isoform_ratios[tf_nb])))
                            if (gene_isoform_ratios is not None and tf_nb in gene_isoform_ratios)
                            else 1.0
                        )
                        sh_lo_tb = 0.0
                        sh_hi_tb = u_max_tb if tf_nb in direct_target_genes else 0.0
                    else:
                        sh_pt_tb = (
                            max(0.0, min(1.0, float((candidate_meta_by_gene.get(tf_nb) or {}).get("mean_isoform_ratio", 1.0))))
                            if tf_nb in direct_target_genes
                            else 0.0
                        )
                        has_pinned_tb = bool(
                            (gene_isoform_ratios is not None and tf_nb in gene_isoform_ratios)
                            or (utr_isoform_profiles is not None and tf_nb in utr_isoform_profiles)
                        )
                        if tf_nb in direct_target_genes and not has_pinned_tb and (0.0 < sh_pt_tb < 1.0 - 1e-6 or abs(fc_hi_tb - fc_lo_tb) > 1e-9):
                            sh_lo_tb, sh_hi_tb = 0.0, 1.0
                        else:
                            sh_lo_tb, sh_hi_tb = sh_pt_tb, sh_pt_tb
                    d_lo_tb, d_hi_tb = _ec._bound_continuous_tf_drive_box(fc_lo_tb, fc_hi_tb, sh_lo_tb, sh_hi_tb, s_mult_box)
                    if max(abs(d_lo_tb), abs(d_hi_tb)) > 1e-12:
                        box_drv_ivs.append((k_tb, d_lo_tb, d_hi_tb))
                if box_drv_ivs:
                    for gn_bx, tpm_bx in baseline_tpm.items():
                        if float(tpm_bx) < 1.0 or gn_bx not in g2i_tf_box:
                            continue
                        gi_bx = g2i_tf_box[gn_bx]
                        lo_s_bx, hi_s_bx = 0.0, 0.0
                        for k_tb, d_lo_tb, d_hi_tb in box_drv_ivs:
                            w_bx = float(w_tf_box[k_tb, gi_bx]) if (_ec.HAS_NUMPY and isinstance(w_tf_box, _ec.np.ndarray)) else float(w_tf_box[k_tb][gi_bx])
                            if w_bx == 0.0:
                                continue
                            p1_bx, p2_bx = d_lo_tb * w_bx, d_hi_tb * w_bx
                            lo_s_bx += min(p1_bx, p2_bx)
                            hi_s_bx += max(p1_bx, p2_bx)
                        den_bx = float(den_tf_box[gi_bx])
                        tf_box_outer_delta_by_gene[gn_bx] = (tf_cascade_eta * (lo_s_bx / den_bx), tf_cascade_eta * (hi_s_bx / den_bx))
            for row in data_b_rows:
                if float(row.get("dataA_tpm") or 0.0) <= 0.0:
                    continue
                g_ad = str(row["Gene_Symbol"])
                in_unknown_utr_g = g_ad in pert_unknown_utr_genes
                if (
                    not is_coupled_p
                    and not has_shared_tf_coupling
                    and g_ad not in pert_aff_disc_genes
                    and not in_unknown_utr_g
                ):
                    continue
                mid_ad = float(row.get("log2_fold_change") or 0.0)
                mid_prim_ad = float(row.get("primary_ago2_log2fc") or 0.0)
                cand_states_tot_g: list[tuple[dict[Any, tuple[float, float | None]], dict[str, list[dict[str, Any]]] | None, float, float]] = [
                    ({}, utr_isoform_profiles, mid_prim_ad, mid_ad)
                ] + [
                    (a_m, u_m, float(pm_p.get(g_ad, mid_prim_ad)), float(tm_p.get(g_ad, mid_ad)))
                    for a_m, u_m, pm_p, tm_p in trial_records_p
                ]
                min_st_g = min(cand_states_tot_g, key=lambda x: x[3])
                max_st_g = max(cand_states_tot_g, key=lambda x: x[3])
                lo_ad = float(min_st_g[3])
                hi_ad = float(max_st_g[3])
                min_prim_st_g = min(cand_states_tot_g, key=lambda x: x[2])
                max_prim_st_g = max(cand_states_tot_g, key=lambda x: x[2])
                lo_prim_ad = float(min_prim_st_g[2])
                hi_prim_ad = float(max_prim_st_g[2])

                gene_aff_cert = bool(pert_aff_certified_by_gene.get(g_ad, pert_aff_certified))
                utr_only_cert_row = bool(row.get("utr_only_enclosure_certified", False))
                joint_cert_row = bool(gene_aff_cert and pert_utr_encl_ok_global and utr_only_cert_row)
                if (
                    abs(hi_ad - lo_ad) <= 1e-12
                    and abs(hi_prim_ad - lo_prim_ad) <= 1e-12
                    and g_ad not in pert_aff_disc_genes
                    and not in_unknown_utr_g
                    and joint_cert_row
                ):
                    continue

                # Update primary-MRE-only layer bounds (`primary_isoform_*`) independently from total-effect bounds (`isoform_*`)!
                p_prev_lo = float(row.get("primary_isoform_min_log2fc", mid_prim_ad))
                p_prev_hi = float(row.get("primary_isoform_max_log2fc", mid_prim_ad))
                p_ach_prev_lo = float(row.get("primary_isoform_achieved_min_log2fc", p_prev_lo))
                p_ach_prev_hi = float(row.get("primary_isoform_achieved_max_log2fc", p_prev_hi))
                joint_prim_lo = min(p_prev_lo, lo_prim_ad)
                joint_prim_hi = max(p_prev_hi, hi_prim_ad)
                joint_prim_ach_lo = min(p_ach_prev_lo, lo_prim_ad)
                joint_prim_ach_hi = max(p_ach_prev_hi, hi_prim_ad)
                pert_primary_aff_bounds_by_gene[g_ad] = (round(lo_prim_ad, 6), round(hi_prim_ad, 6))
                row["primary_isoform_min_log2fc"] = round(joint_prim_lo, 8)
                row["primary_isoform_max_log2fc"] = round(joint_prim_hi, 8)
                row["primary_isoform_achieved_min_log2fc"] = round(joint_prim_ach_lo, 8)
                row["primary_isoform_achieved_max_log2fc"] = round(joint_prim_ach_hi, 8)
                row["primary_isoform_outer_min_log2fc"] = (math.floor(joint_prim_lo * 1e8) / 1e8) if joint_cert_row else None
                row["primary_isoform_outer_max_log2fc"] = (math.ceil(joint_prim_hi * 1e8) / 1e8) if joint_cert_row else None

                pert_aff_bounds_by_gene[g_ad] = (round(lo_ad, 6), round(hi_ad, 6))
                row["affinity_min_log2fc"] = round(lo_ad, 6)
                row["affinity_max_log2fc"] = round(hi_ad, 6)
                utr_lo_prev = float(row.get("utr_only_min_log2fc", mid_ad))
                utr_hi_prev = float(row.get("utr_only_max_log2fc", mid_ad))
                ach_lo_prev = float(row.get("isoform_achieved_min_log2fc") if row.get("isoform_achieved_min_log2fc") is not None else utr_lo_prev)
                ach_hi_prev = float(row.get("isoform_achieved_max_log2fc") if row.get("isoform_achieved_max_log2fc") is not None else utr_hi_prev)
                joint_ach_lo = min(ach_lo_prev, lo_ad)
                joint_ach_hi = max(ach_hi_prev, hi_ad)
                joint_lo_ad = min(utr_lo_prev, lo_ad)
                joint_hi_ad = max(utr_hi_prev, hi_ad)
                if g_ad in tf_box_outer_delta_by_gene:
                    bx_c_lo, bx_c_hi = tf_box_outer_delta_by_gene[g_ad]
                    joint_lo_ad = min(joint_lo_ad, joint_prim_lo + bx_c_lo)
                    joint_hi_ad = max(joint_hi_ad, joint_prim_hi + bx_c_hi)

                # Replay-verify min & max witnesses using ONLY public JSON overrides (`<= 1e-8` error + 0 sign/1.5x mismatches)!
                need_witness_check = bool(
                    g_ad in pert_aff_disc_genes
                    or in_unknown_utr_g
                    or abs(hi_ad - lo_ad) > 1e-6
                    or (lo_ad < -1e-6 and hi_ad > 1e-6)
                    or (min(abs(joint_lo_ad), abs(joint_hi_ad)) < thr_1_5x - 1e-9 and max(abs(joint_lo_ad), abs(joint_hi_ad)) >= thr_1_5x - 1e-9)
                )
                replay_both_ok = True
                if need_witness_check:
                    min_repro_ov: dict[str, Any] = {}
                    max_repro_ov: dict[str, Any] = {}
                    min_aff_ser = _serialize_pert_ov_map(min_st_g[0])
                    max_aff_ser = _serialize_pert_ov_map(max_st_g[0])
                    if min_aff_ser:
                        min_repro_ov["siteAffinityOverrides"] = min_aff_ser
                    if max_aff_ser:
                        max_repro_ov["siteAffinityOverrides"] = max_aff_ser
                    min_utr_ser = _serialize_pert_utr_profiles(min_st_g[1])
                    max_utr_ser = _serialize_pert_utr_profiles(max_st_g[1])
                    if min_utr_ser:
                        min_repro_ov["utrIsoformProfiles"] = min_utr_ser
                    if max_utr_ser:
                        max_repro_ov["utrIsoformProfiles"] = max_utr_ser
                    if step2_supplied_utr_seqs and parsed_pert_utr_seqs:
                        if min_utr_ser:
                            min_repro_ov["utrSequences"] = [dict(x_sq) for x_sq in parsed_pert_utr_seqs]
                        if max_utr_ser:
                            max_repro_ov["utrSequences"] = [dict(x_sq) for x_sq in parsed_pert_utr_seqs]
                    rep_min_prim_map, rep_min_tot_map = _replay_pert_from_public_overrides(min_repro_ov)
                    rep_max_prim_map, rep_max_tot_map = _replay_pert_from_public_overrides(max_repro_ov)
                    rep_min_v = float(rep_min_tot_map.get(g_ad, mid_ad))
                    rep_max_v = float(rep_max_tot_map.get(g_ad, mid_ad))
                    rep_min_prim_v = float(rep_min_prim_map.get(g_ad, mid_prim_ad))
                    rep_max_prim_v = float(rep_max_prim_map.get(g_ad, mid_prim_ad))
                    err_min_v = abs(rep_min_v - lo_ad)
                    err_max_v = abs(rep_max_v - hi_ad)
                    sign_min_ok = bool(abs(lo_ad) <= 1e-9 or abs(rep_min_v) <= 1e-9 or ((lo_ad > 0.0) == (rep_min_v > 0.0)))
                    sign_max_ok = bool(abs(hi_ad) <= 1e-9 or abs(rep_max_v) <= 1e-9 or ((hi_ad > 0.0) == (rep_max_v > 0.0)))
                    c15_min_ok = bool(
                        abs(abs(lo_ad) - thr_1_5x) <= 1e-9
                        or ((abs(lo_ad) >= thr_1_5x - 1e-9) == (abs(rep_min_v) >= thr_1_5x - 1e-9))
                    )
                    c15_max_ok = bool(
                        abs(abs(hi_ad) - thr_1_5x) <= 1e-9
                        or ((abs(hi_ad) >= thr_1_5x - 1e-9) == (abs(rep_max_v) >= thr_1_5x - 1e-9))
                    )
                    min_w_ok = bool(err_min_v <= 1e-8 and sign_min_ok and c15_min_ok)
                    max_w_ok = bool(err_max_v <= 1e-8 and sign_max_ok and c15_max_ok)
                    replay_both_ok = bool(min_w_ok and max_w_ok)
                    if not replay_both_ok:
                        pert_aff_witness_verified = False
                        joint_cert_row = False
                    min_w_rec = {
                        "witnessVerified": min_w_ok,
                        "effectLayer": candidate_table_effect_layer,
                        "predictedLog2FC": round(lo_ad, 8),
                        "replayedPredictedLog2FC": round(rep_min_v, 8),
                        "predictedPrimaryLog2FC": round(float(min_st_g[2]), 8),
                        "replayedPrimaryLog2FC": round(rep_min_prim_v, 8),
                        "replayAbsErrorLog2FC": float(f"{err_min_v:.3e}"),
                        "replaySignConsistent": sign_min_ok,
                        "replay1_5xConsistent": c15_min_ok,
                        "reproduciblePayloadOverrides": min_repro_ov,
                    }
                    max_w_rec = {
                        "witnessVerified": max_w_ok,
                        "effectLayer": candidate_table_effect_layer,
                        "predictedLog2FC": round(hi_ad, 8),
                        "replayedPredictedLog2FC": round(rep_max_v, 8),
                        "predictedPrimaryLog2FC": round(float(max_st_g[2]), 8),
                        "replayedPrimaryLog2FC": round(rep_max_prim_v, 8),
                        "replayAbsErrorLog2FC": float(f"{err_max_v:.3e}"),
                        "replaySignConsistent": sign_max_ok,
                        "replay1_5xConsistent": c15_max_ok,
                        "reproduciblePayloadOverrides": max_repro_ov,
                    }
                    jw_entry_g: dict[str, Any] = {
                        "witnessVerified": replay_both_ok,
                        "enclosureCertified": joint_cert_row,
                        "effectLayer": candidate_table_effect_layer,
                        "minWitness": min_w_rec,
                        "maxWitness": max_w_rec,
                    }
                    if lo_ad < -1e-6 and hi_ad > 1e-6 and replay_both_ok:
                        jw_entry_g["negativeWitness"] = min_w_rec
                        jw_entry_g["positiveWitness"] = max_w_rec
                    joint_witnesses_by_gene[g_ad] = jw_entry_g

                p_ss_f, p_c15_f = _classify_sign_and_15_from_interval(
                    joint_prim_lo,
                    joint_prim_hi,
                    certified=joint_cert_row,
                    verified_flip=(joint_prim_ach_lo < -1e-6 and joint_prim_ach_hi > 1e-6 and replay_both_ok),
                )
                row["primary_isoform_sign_status"] = p_ss_f
                row["primary_isoform_candidate_1_5x_status"] = p_c15_f

                row["isoform_min_log2fc"] = round(joint_lo_ad, 8)
                row["isoform_max_log2fc"] = round(joint_hi_ad, 8)
                row["isoform_achieved_min_log2fc"] = round(joint_ach_lo, 8)
                row["isoform_achieved_max_log2fc"] = round(joint_ach_hi, 8)
                row["isoform_outer_min_log2fc"] = (math.floor(joint_lo_ad * 1e8) / 1e8) if joint_cert_row else None
                row["isoform_outer_max_log2fc"] = (math.ceil(joint_hi_ad * 1e8) / 1e8) if joint_cert_row else None
                row["isoform_bound_guarantee"] = pert_aff_guar_by_gene.get(
                    g_ad,
                    "exact_joint_utr_and_affinity_cartesian" if joint_cert_row else "sampled_joint_utr_and_affinity_range_only",
                )

                # Update primary `isoform_sign_status` & `isoform_direction_robust` strictly on the JOINT `(UTR, affinity)` total-effect domain!
                if row.get("utr_only_sign_status") == "sign_flip_confirmed" or (lo_ad < -1e-6 and hi_ad > 1e-6 and replay_both_ok):
                    row["isoform_sign_status"] = "sign_flip_confirmed"
                    row["isoform_direction_robust"] = False
                elif joint_ach_lo < -1e-6 and joint_ach_hi > 1e-6:
                    row["isoform_sign_status"] = "unresolved"
                    row["isoform_direction_robust"] = "indeterminate"
                elif joint_cert_row and (
                    joint_lo_ad > 1e-7
                    or joint_hi_ad < -1e-7
                    or (abs(joint_lo_ad) <= 1e-11 and abs(joint_hi_ad) <= 1e-11)
                ):
                    row["isoform_sign_status"] = "sign_flip_excluded"
                    row["isoform_direction_robust"] = True
                else:
                    row["isoform_sign_status"] = "unresolved"
                    row["isoform_direction_robust"] = "indeterminate"

                ach_max_abs_ad = max(abs(joint_ach_lo), abs(joint_ach_hi))
                ach_min_abs_ad = 0.0 if (joint_ach_lo <= 0.0 <= joint_ach_hi) else min(abs(joint_ach_lo), abs(joint_ach_hi))
                max_abs_ad = max(abs(joint_lo_ad), abs(joint_hi_ad))
                min_abs_ad = 0.0 if (joint_lo_ad <= 0.0 <= joint_hi_ad) else min(abs(joint_lo_ad), abs(joint_hi_ad))
                if ach_min_abs_ad < thr_1_5x - 1e-9 and ach_max_abs_ad >= thr_1_5x - 1e-9 and replay_both_ok:
                    row["isoform_candidate_1_5x_status"] = (
                        "joint_utr_and_affinity_assumption_dependent"
                        if ((in_unknown_utr_g or bool(pert_unknown_utr_genes)) and bool(pert_site_vars))
                        else ("affinity_assumption_dependent" if bool(pert_site_vars) else "utr_share_assumption_dependent")
                    )
                    row["isoform_threshold_1_5x_robust"] = False
                    affinity_assumption_dependent_genes.append(g_ad)
                elif (not joint_cert_row) or (min_abs_ad < thr_1_5x - 1e-9 and max_abs_ad >= thr_1_5x - 1e-9):
                    row["isoform_candidate_1_5x_status"] = (
                        "undetermined_unbounded_affinity_space"
                        if (not gene_aff_cert and pert_utr_encl_ok_global)
                        else "undetermined_joint_utr_affinity_space"
                    )
                    row["isoform_threshold_1_5x_robust"] = "indeterminate"
                    affinity_undetermined_genes.append(g_ad)
                elif min_abs_ad >= thr_1_5x - 1e-9 and (joint_lo_ad * joint_hi_ad > 0.0):
                    row["isoform_candidate_1_5x_status"] = "robustly_included_1_5x"
                    row["isoform_threshold_1_5x_robust"] = True
                else:
                    row["isoform_candidate_1_5x_status"] = "robustly_excluded_1_5x"
                    row["isoform_threshold_1_5x_robust"] = True

        # Unified pre-steady-state time-course relaxation (`Ext-2`):
        # - Unspecified / None / "" -> steady state (`t = +inf`).
        # - `0` / `0.0` -> exact baseline (`m_g(0) = m_g^(A)`, zero change, continuous as `t -> 0+`).
        # - `< 0` / non-finite -> raises `ValueError`.
        # Recomputes surviving molecule units, `dataB_tpm`, `compositional_closure_gamma`, `compositional_tpm_log2fc`,
        # channel attributions, and candidate tables AT `t` so all compositional identities hold to rounding precision!
        assay_hours_s2: float | None = None
        for _src_d in (
            payload,
            payload.get("options") if isinstance(payload.get("options"), dict) else None,
            state.get("options") if isinstance(state.get("options"), dict) else None,
            state,
        ):
            if isinstance(_src_d, dict) and "assayDurationHours" in _src_d:
                _raw_ah = _src_d.get("assayDurationHours")
                if _raw_ah in (None, ""):
                    assay_hours_s2 = None
                else:
                    if isinstance(_raw_ah, bool):
                        raise ValueError("assayDurationHours must be a non-negative number of hours or None.")
                    _val_ah = float(_raw_ah)
                    if not math.isfinite(_val_ah) or _val_ah < 0.0:
                        raise ValueError("assayDurationHours must be a finite non-negative number (>= 0) or None.")
                    assay_hours_s2 = _val_ah
                break
        sidecar_atlas_s2 = _ec.get_biophysical_sidecar_atlas()

        if assay_hours_s2 is not None and data_b_rows:
            tot_tpm_a_t = math.fsum(max(0.0, float(r_t.get("dataA_tpm") or 0.0)) for r_t in data_b_rows)
            if tot_tpm_a_t <= 0.0:
                tot_tpm_a_t = 1_000_000.0
            unnorm_b_t: list[float] = []
            lfc_t_list: list[float] = []
            time_params = {}
            for r_t in data_b_rows:
                g_t = str(r_t.get("Gene_Symbol") or "")
                tpm_a_g = max(0.0, float(r_t.get("dataA_tpm") or 0.0))
                s_a_g = float(survival_factor_a.get(g_t, 0.0)) if survival_factor_a else 0.0
                if not (0.0 < s_a_g <= 1.0):
                    s_a_g = 1.0 / max(1.0, float(r_t.get("correction_R") or r_t.get("repression_headroom_fold") or 1.0))
                hl_g = sidecar_atlas_s2.get_gene_basal_halflife_hours(g_t, 9.0)
                time_params[g_t] = (s_a_g, hl_g)
                if tpm_a_g <= 0.0:
                    _time_align_uncertainty(r_t, 0.0, 0.0, 0.0, hl_g, False)
                    unnorm_b_t.append(0.0)
                    lfc_t_list.append(0.0)
                    continue
                if assay_hours_s2 == 0.0:
                    prim_t = 0.0
                    tf_t = 0.0
                    lfc_t = 0.0
                else:
                    lfc_ss = (
                        float(r_t["log2_fold_change"])
                        if isinstance(r_t.get("log2_fold_change"), (int, float)) and math.isfinite(float(r_t["log2_fold_change"]))
                        else 0.0
                    )
                    tf_ss = float(r_t.get("tf_cascade_log2fc") or 0.0)
                    prim_ss_raw = r_t.get("primary_ago2_log2fc")
                    prim_ss = float(prim_ss_raw) if isinstance(prim_ss_raw, (int, float)) and math.isfinite(float(prim_ss_raw)) else (lfc_ss - tf_ss)
                    prim_t = _ec.apply_pre_steady_state_relaxation(
                        prim_ss,
                        baseline_survival=s_a_g,
                        assay_duration_hours=assay_hours_s2,
                        basal_half_life_hours=hl_g,
                    )
                    if abs(tf_ss) > 1e-12:
                        # Second-order delayed transcriptional relaxation (`O(t^2)` at `t -> 0+`, `tf_ss` as `t -> +inf`)
                        tf_gate = _tf_time_gate(assay_hours_s2, hl_g)
                        tf_t = tf_ss * tf_gate
                    else:
                        tf_t = 0.0
                    lfc_t = prim_t + tf_t

                # Scale primary counterfactual attribution channels so their sum matches `prim_t`
                prim_ss_prev = float(r_t.get("primary_ago2_log2fc") or 0.0)
                # Limit of prim(t) / prim_ss at exact cancellation.
                ch_sc = (prim_t / prim_ss_prev if prim_ss_prev else
                         -math.expm1(-math.log(2.0) * assay_hours_s2 / (hl_g * s_a_g)))
                for ch_col in ("perturbed_mirna_log2fc", "endogenous_displacement_log2fc", "sibling_family_log2fc", "other_mirnas_log2fc"):
                    if isinstance(r_t.get(ch_col), (int, float)):
                        r_t[ch_col] = round(float(r_t[ch_col]) * ch_sc, 6)
                if isinstance(r_t.get("nonlinear_interaction_log2fc"), (int, float)):
                    p_c = float(r_t.get("perturbed_mirna_log2fc") or 0.0)
                    s_c = float(r_t.get("sibling_family_log2fc") or 0.0)
                    o_c = float(r_t.get("other_mirnas_log2fc") or 0.0)
                    r_t["nonlinear_interaction_log2fc"] = round(prim_t - (p_c + s_c + o_c), 6)
                if isinstance(r_t.get("attribution_reconstruction_error_log2fc"), (int, float)):
                    r_t["attribution_reconstruction_error_log2fc"] = round(
                        float(r_t["attribution_reconstruction_error_log2fc"]) * ch_sc, 8
                    )
                _time_align_uncertainty(r_t, prim_t, lfc_t, assay_hours_s2, hl_g, tf_cascade_eta > 0.0)
                r_t["primary_ago2_log2fc"] = round(prim_t, 8)
                r_t["tf_cascade_log2fc"] = round(tf_t, 8)
                lfc_r8 = round(lfc_t, 8)
                lfc_t_list.append(lfc_r8)
                unnorm_b_t.append(tpm_a_g * math.pow(2.0, lfc_r8))

            tot_unnorm_b_t = math.fsum(unnorm_b_t)
            gamma_t = (tot_tpm_a_t / tot_unnorm_b_t) if tot_unnorm_b_t > 0.0 else 1.0
            if assay_hours_s2 == 0.0:
                gamma_t = 1.0
            gamma_t_r10 = round(gamma_t, 10)
            for idx_rt, r_t in enumerate(data_b_rows):
                g_t = str(r_t.get("Gene_Symbol") or "")
                tpm_a_g = max(0.0, float(r_t.get("dataA_tpm") or 0.0))
                lfc_v8 = lfc_t_list[idx_rt]
                if tpm_a_g <= 0.0:
                    tpm_b_g = 0.0
                    comp_lfc_g = 0.0
                elif assay_hours_s2 == 0.0:
                    tpm_b_g = tpm_a_g
                    comp_lfc_g = 0.0
                else:
                    tpm_b_g = (unnorm_b_t[idx_rt] / max(1e-18, tot_unnorm_b_t)) * tot_tpm_a_t
                    comp_lfc_g = round(math.log2(max(1e-30, tpm_b_g) / tpm_a_g), 8)
                data_b_map[g_t] = tpm_b_g
                r_t["dataB_tpm"] = round(tpm_b_g, 8)
                r_t["compositional_closure_gamma"] = gamma_t_r10
                r_t["compositional_tpm_log2fc"] = comp_lfc_g
                r_t["log2_fold_change"] = lfc_v8
                if abs(lfc_v8) <= 1e-11:
                    r_t["direction"] = "unchanged"
                    r_t["fold_change"] = 1.0
                    if assay_hours_s2 == 0.0:
                        r_t["zero_effect_reason"] = "zero_assay_duration_baseline"
                elif lfc_v8 > 0.0:
                    r_t["direction"] = "up"
                    r_t["fold_change"] = round(math.pow(2.0, lfc_v8), 8)
                    r_t["zero_effect_reason"] = ""
                else:
                    r_t["direction"] = "down"
                    r_t["fold_change"] = round(math.pow(2.0, -lfc_v8), 8)
                    r_t["zero_effect_reason"] = ""

            # Do not display steady-state witnesses or counts as measurements at t.
            iso_ambig_genes = []
            joint_witnesses_by_gene = {}
            pert_aff_certified = pert_aff_witness_verified = False
            affinity_assumption_dependent_genes = []
            affinity_undetermined_genes = [] if assay_hours_s2 == 0 else list(pert_aff_disc_genes)
            pert_primary_aff_bounds_by_gene = {}
            pert_aff_bounds_by_gene = {}
            isoform_cooccurrence_summary["timeScope"] = "finite_time_conditional_envelopes"
            if isinstance(locus_diagnostics, dict) and "topLocusDirectionRobustTargets" in locus_diagnostics:
                locus_diagnostics.update(locusDirectionRobustDirectTargetCount=None,
                                         interiorSignFlipDirectTargetCount=None,
                                         topLocusDirectionRobustTargets=[])

        # Single authoritative final-table uncertainty aggregator (Round-21 Item 8):
        # Independently aggregates `signFlipCount`, `candidateInclusionFlipCount1_5x` (NEVER conflating sub-1.5x sign flips
        # with 1.5x candidate list entry/exit!), `indeterminateRobustnessGeneCount`, `ambiguousGeneCount`, and `topAmbiguousGenes`
        # directly from finalized `data_b_rows` so GUI, JSON, and CSV are 100% consistent!
        existing_ambig_by_g = {str(x["Gene_Symbol"]): dict(x) for x in iso_ambig_genes}
        final_sign_cnts: Counter[str] = Counter()
        final_c15_cnts: Counter[str] = Counter()
        final_prim_sign_cnts: Counter[str] = Counter()
        final_prim_c15_cnts: Counter[str] = Counter()
        final_sign_flip_genes: list[str] = []
        final_cand_15_flip_genes: list[str] = []
        final_indeterminate_genes: list[str] = []
        final_ambig_records: list[dict[str, Any]] = []
        final_max_w = 0.0
        final_max_prim_w = 0.0
        cand_15_flip_statuses = {
            "threshold_1_5x_flip_confirmed",
            "utr_share_assumption_dependent",
            "affinity_assumption_dependent",
            "joint_utr_and_affinity_assumption_dependent",
        }
        indet_c15_statuses = {
            "unresolved",
            "undetermined_unbounded_affinity_space",
            "undetermined_joint_utr_affinity_space",
            "undetermined_coupled_utr_share_space",
        }
        for r_fin in data_b_rows:
            if float(r_fin.get("dataA_tpm") or 0.0) <= 0.0:
                continue
            g_fin = str(r_fin["Gene_Symbol"])
            ss_fin = str(r_fin.get("isoform_sign_status") or "sign_flip_excluded")
            c15_fin = str(r_fin.get("isoform_candidate_1_5x_status") or "robustly_excluded_1_5x")
            p_ss_fin = str(r_fin.get("primary_isoform_sign_status") or "sign_flip_excluded")
            p_c15_fin = str(r_fin.get("primary_isoform_candidate_1_5x_status") or "robustly_excluded_1_5x")
            final_sign_cnts[ss_fin] += 1
            final_c15_cnts[c15_fin] += 1
            final_prim_sign_cnts[p_ss_fin] += 1
            final_prim_c15_cnts[p_c15_fin] += 1

            # Separate 1.5x candidate-list flip (`candidateInclusionFlipCount1_5x` / `isoform_threshold_1_5x_robust`)
            # from sub-threshold sign flip (`signFlipCount` / `isoform_direction_robust`), while `isoform_candidate_inclusion_robust`
            # represents joint `(direction AND 1.5x threshold)` robustness!
            is_15_cand_flip = bool(
                c15_fin in cand_15_flip_statuses or (c15_fin == "robustly_included_1_5x" and ss_fin == "sign_flip_confirmed")
            )
            is_15_cand_indet = bool(
                c15_fin in indet_c15_statuses or (c15_fin == "robustly_included_1_5x" and ss_fin == "unresolved")
            )
            if is_15_cand_flip:
                final_cand_15_flip_genes.append(g_fin)
                r_fin["isoform_threshold_1_5x_robust"] = False
            elif is_15_cand_indet:
                r_fin["isoform_threshold_1_5x_robust"] = "indeterminate"
            else:
                r_fin["isoform_threshold_1_5x_robust"] = True

            if ss_fin == "sign_flip_confirmed" or is_15_cand_flip:
                cand_inc_rob: bool | str = False
            elif ss_fin == "unresolved" or is_15_cand_indet:
                cand_inc_rob = "indeterminate"
            else:
                cand_inc_rob = True
            r_fin["isoform_candidate_inclusion_robust"] = cand_inc_rob

            if ss_fin == "sign_flip_confirmed":
                final_sign_flip_genes.append(g_fin)
            if ss_fin == "unresolved" or is_15_cand_indet:
                final_indeterminate_genes.append(g_fin)

            lo_fin = float(r_fin.get("isoform_min_log2fc") or 0.0)
            hi_fin = float(r_fin.get("isoform_max_log2fc") or 0.0)
            w_fin = abs(hi_fin - lo_fin)
            if w_fin > final_max_w:
                final_max_w = w_fin
            plo_fin = float(r_fin.get("primary_isoform_min_log2fc") or 0.0)
            phi_fin = float(r_fin.get("primary_isoform_max_log2fc") or 0.0)
            pw_fin = abs(phi_fin - plo_fin)
            if pw_fin > final_max_prim_w:
                final_max_prim_w = pw_fin

            is_uncertain_gene = bool(
                ss_fin != "sign_flip_excluded"
                or cand_inc_rob is not True
                or g_fin in existing_ambig_by_g
            )
            if is_uncertain_gene:
                bg_fin = str(r_fin.get("isoform_bound_guarantee") or "exact_unique_configuration")
                bs_fin = str(r_fin.get("isoform_bound_scope") or coupled_bound_scope_default)
                prev_amb = existing_ambig_by_g.get(g_fin) or {}
                final_ambig_records.append(
                    {
                        "Gene_Symbol": g_fin,
                        "pointLog2FC": round(float(r_fin.get("log2_fold_change") or 0.0), 6),
                        "primaryPointLog2FC": round(float(r_fin.get("primary_ago2_log2fc") or 0.0), 6),
                        "tfCascadeLog2FC": round(float(r_fin.get("tf_cascade_log2fc") or 0.0), 6),
                        "ambiguousPhysicalSiteCount": int(prev_amb.get("ambiguousPhysicalSiteCount") or (1 if g_fin in pert_aff_disc_genes else 0)),
                        "nestedLog2FC": prev_amb.get("nestedLog2FC", round(float(r_fin.get("log2_fold_change") or 0.0), 4)),
                        "dispersedLog2FC": prev_amb.get("dispersedLog2FC", round(float(r_fin.get("log2_fold_change") or 0.0), 4)),
                        "minLog2FC": round(lo_fin, 6),
                        "maxLog2FC": round(hi_fin, 6),
                        "outerMinLog2FC": r_fin.get("isoform_outer_min_log2fc"),
                        "outerMaxLog2FC": r_fin.get("isoform_outer_max_log2fc"),
                        "achievedMinLog2FC": r_fin.get("isoform_achieved_min_log2fc"),
                        "achievedMaxLog2FC": r_fin.get("isoform_achieved_max_log2fc"),
                        "primaryMinLog2FC": round(plo_fin, 6),
                        "primaryMaxLog2FC": round(phi_fin, 6),
                        "boundWidthLog2FC": round(w_fin, 6),
                        "boundGuarantee": bg_fin,
                        "boundGuaranteeLabel": _ec.ISOFORM_BOUND_GUARANTEE_LABELS.get(bg_fin, bg_fin),
                        "boundScope": bs_fin,
                        "boundScopeLabel": _ec.ISOFORM_BOUND_SCOPE_LABELS.get(bs_fin, bs_fin),
                        "signStatus": ss_fin,
                        "signStatusLabel": _ec.ISOFORM_SIGN_STATUS_LABELS.get(ss_fin, ss_fin),
                        "directionRobust": r_fin.get("isoform_direction_robust"),
                        "candidate1_5xStatus": c15_fin,
                        "candidate1_5xStatusLabel": _ec.ISOFORM_CANDIDATE_1_5X_STATUS_LABELS.get(c15_fin, c15_fin),
                        "threshold1_5xRobust": r_fin.get("isoform_threshold_1_5x_robust"),
                        "candidateInclusionRobust": cand_inc_rob,
                        "signFlipWitnessAudit": joint_witnesses_by_gene.get(g_fin) or prev_amb.get("signFlipWitnessAudit"),
                    }
                )

        final_ambig_records.sort(
            key=lambda x: (
                0 if x["signStatus"] == "sign_flip_confirmed" else 1,
                0 if x["candidateInclusionRobust"] is False else 1,
                0 if (x["signStatus"] == "unresolved" or x["candidateInclusionRobust"] == "indeterminate") else 1,
                -float(x["boundWidthLog2FC"]),
                str(x["Gene_Symbol"]),
            )
        )
        isoform_cooccurrence_summary["candidateTableEffectLayer"] = candidate_table_effect_layer
        isoform_cooccurrence_summary["boundsTargetColumn"] = "log2_fold_change"
        isoform_cooccurrence_summary["primaryMreBoundsColumns"] = [
            "primary_isoform_min_log2fc",
            "primary_isoform_max_log2fc",
            "primary_isoform_outer_min_log2fc",
            "primary_isoform_outer_max_log2fc",
        ]
        isoform_cooccurrence_summary["ambiguousGeneCount"] = len(final_ambig_records)
        isoform_cooccurrence_summary["signFlipCount"] = len(final_sign_flip_genes)
        isoform_cooccurrence_summary["signFlipGenes"] = sorted(final_sign_flip_genes)
        isoform_cooccurrence_summary["candidateInclusionFlipCount1_5x"] = len(final_cand_15_flip_genes)
        isoform_cooccurrence_summary["candidateInclusionFlip1_5xGenes"] = sorted(final_cand_15_flip_genes)
        isoform_cooccurrence_summary["indeterminateRobustnessGeneCount"] = len(final_indeterminate_genes)
        isoform_cooccurrence_summary["indeterminateRobustnessGenes"] = sorted(final_indeterminate_genes)
        isoform_cooccurrence_summary["maxLog2fcBoundWidth"] = round(final_max_w, 6)
        isoform_cooccurrence_summary["maxPrimaryLog2fcBoundWidth"] = round(final_max_prim_w, 6)
        isoform_cooccurrence_summary["signStatusCounts"] = dict(final_sign_cnts)
        isoform_cooccurrence_summary["candidate1_5xStatusCounts"] = dict(final_c15_cnts)
        isoform_cooccurrence_summary["primaryMreLayerSummary"] = {
            "maxPrimaryLog2fcBoundWidth": round(final_max_prim_w, 6),
            "signStatusCounts": dict(final_prim_sign_cnts),
            "candidate1_5xStatusCounts": dict(final_prim_c15_cnts),
            "primaryAffinityLog2fcBoundsByGene": {
                k_pb: [v_pb[0], v_pb[1]] for k_pb, v_pb in sorted(pert_primary_aff_bounds_by_gene.items())
            },
        }
        isoform_cooccurrence_summary["topAmbiguousGenes"] = final_ambig_records[:25]
        isoform_cooccurrence_summary["_allAmbiguousWitnessesByGene"] = {
            str(ug_a["Gene_Symbol"]): ug_a["signFlipWitnessAudit"]
            for ug_a in final_ambig_records
            if isinstance(ug_a, dict) and ug_a.get("Gene_Symbol") and isinstance(ug_a.get("signFlipWitnessAudit"), dict)
        }
        isoform_cooccurrence_summary["affinityDiscrepantGeneCount"] = len(pert_aff_disc_genes)
        isoform_cooccurrence_summary["affinityEnclosureCertified"] = bool(
            pert_aff_certified
            and pert_aff_witness_verified
            and (not pert_unknown_utr_genes or eff_matching_mode not in {"continuous_langmuir", "target_depletion_only"})
        )
        isoform_cooccurrence_summary["affinityWitnessVerifiedByReplay"] = pert_aff_witness_verified
        isoform_cooccurrence_summary["affinityAssumptionDependent1_5xGenes"] = sorted(set(affinity_assumption_dependent_genes))
        isoform_cooccurrence_summary["affinityUndetermined1_5xGenes"] = sorted(set(affinity_undetermined_genes))
        isoform_cooccurrence_summary["affinityLog2fcBoundsByGene"] = {
            k_ab: [v_ab[0], v_ab[1]] for k_ab, v_ab in sorted(pert_aff_bounds_by_gene.items())
        }
        isoform_cooccurrence_summary["jointSignAndAffinityWitnessesByGene"] = joint_witnesses_by_gene

        # Exogenous/unmeasured fine-grid dose-range stability across [5%, 10%, 15%, 25%, 35%, 45%, 50%] loaded-pool share (Section 7A)
        eval_dose_stability = assay_hours_s2 != 0.0 and (not point_prediction_only_s2) and _ec.parse_bool_flag(payload.get("evaluateDoseStability"), default=True)
        raw_dose_grid = payload.get("doseGridShares")
        if isinstance(raw_dose_grid, list) and len(raw_dose_grid) >= 2:
            base_dose_grid = sorted({round(float(x), 6) for x in raw_dose_grid if 0.0 < float(x) < 1.0})
        else:
            base_dose_grid = [0.05, 0.10, 0.15, 0.25, 0.35, 0.45, 0.50]
        dose_range_stability: dict[str, Any] = {
            "applicable": False,
            "postPerturbationLoadingMeasured": post_loading_measured,
            "postPerturbationAgo2IpProvenance": post_ip_prov,
            "evaluatedPoolShareRange": None,
            "evaluatedDoseGridShares": None,
            "nominalPoolShare": occupancy,
        }
        if (
            eval_dose_stability
            and preset_mode in {"mimic_occupancy", "lentiviral_occupancy", "cluster_occupancy", "occupancy"}
            and occupancy is not None
            and not post_loading_measured
            and eff_matching_mode in _ec.CONTINUOUS_MATCHING_MODES
        ):
            eval_dose_grid = sorted({round(float(d_v), 6) for d_v in ([0.05, 0.50, float(occupancy)] + base_dose_grid)})
            dose_lfc_maps: dict[float, dict[str, float]] = {}

            def at_time(primary_map, tf_map=None):
                if assay_hours_s2 is None:
                    if tf_map is None:
                        return primary_map
                    return {g: y + tf_map.get(g, 0.0) for g, y in primary_map.items()}
                out = {}
                for g, y in primary_map.items():
                    sa, hl = time_params[g]
                    yp = _ec.apply_pre_steady_state_relaxation(
                        y, baseline_survival=sa, basal_half_life_hours=hl, assay_duration_hours=assay_hours_s2)
                    yt = tf_map.get(g, 0.0) * _tf_time_gate(assay_hours_s2, hl) if tf_map else 0.0
                    out[g] = round(yp + yt, 8)
                return out

            nominal_map = {
                str(r["Gene_Symbol"]): (
                    float(r["log2_fold_change"])
                    if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
                    else 0.0
                )
                for r in data_b_rows
            }
            warm_ff_dose: dict[str, float] | None = (
                {
                    str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                    for mk, vk in (simulation.get("per_guide_equilibrium") or {}).items()
                    if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
                }
                or init_f_free_a
            )
            for d_occ in eval_dose_grid:
                if abs(float(occupancy) - d_occ) <= 1e-9:
                    dose_lfc_maps[d_occ] = nominal_map
                    continue
                d_weights, _ = _ec.build_exogenous_pool_share_weights(
                    base_weights,
                    perturbed_members,
                    canonical,
                    d_occ,
                )
                d_fast_prim: dict[str, float] | None = None
                if (
                    coupled_snap_b is not None
                    and coupled_snap_b.get("_dose_re_solver") is not None
                    and precomp_stab_mrna is not None
                    and post_fixed_loaded_risc is None
                ):
                    d_fast_prim = _ec.solve_dose_grid_lfc_from_coupled_snapshot(
                        coupled_snap_b,
                        d_weights,
                        mrna_profile=precomp_stab_mrna[0],
                        data_a=data_a,
                        correction_r=correction_r,
                        matched_data_a=matched_data_a if matched_data_a else None,
                        corrected_virtual_mrna_a=corrected_virtual_mrna_a,
                        repression_data_a=repression_data_a if repression_data_a else None,
                    )
                if d_fast_prim is not None:
                    if tf_cascade_eta > 0.0:
                        d_dt_shares = (
                            {
                                g_dt: max(0.0, min(1.0, float((candidate_meta_by_gene.get(g_dt) or {}).get("mean_isoform_ratio", 1.0))))
                                for g_dt in direct_target_genes
                            }
                            if candidate_meta_by_gene
                            else None
                        )
                        d_casc_delta, _, _ = _ec.propagate_tf_cascade(
                            db_path,
                            d_fast_prim,
                            baseline_tpm,
                            direct_target_genes,
                            tf_cascade_eta,
                            tf_control_mode=tf_cascade_control,
                            direct_target_shares=d_dt_shares,
                            masked_tf_drivers=masked_tf_drivers_pert,
                            conn=conn,
                        )
                        dose_lfc_maps[d_occ] = at_time(d_fast_prim, d_casc_delta)
                    else:
                        dose_lfc_maps[d_occ] = at_time(d_fast_prim)
                    continue
                d_sim = _ec.simulate_expression_profile(
                    conn,
                    profile_id=int(state["profileId"]),
                    input_type=str(state["inputType"]),
                    mirna_weights=d_weights,
                    matching_mode=eff_matching_mode,
                    max_mirna_molecules=eff_max_mirna,
                    max_mrna_molecules=eff_max_mrna,
                    active_mirna_fraction=active_fraction,
                    observed_cellular_occupancy_measured=cellular_occ_obs_s2,
                    repression_strength=repression_strength,
                    repression_mode=repression_mode,
                    rank_coupling_beta=rank_coupling_beta,
                    ago2_pool_mode=ago2_pool_mode,
                    seed=int(state["randomSeed"]),
                    baseline_tpm=baseline_tpm,
                    raw_mirna_weights=raw_base_weights,
                    target_accessible_fractions=target_accessible_fractions,
                    continuous_survival_formula=continuous_survival_formula,
                    coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                    baseline_subpop_calibration_by_gene=baseline_subpop_cal_a,
                    close_site_interaction_mode=close_site_interaction_mode,
                    steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                    unindexed_guide_background_sink=unindexed_guide_bg_sink,
                    unindexed_guide_background_sink_mode=unindexed_guide_bg_sink_mode,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    base_mirna_weight_sum=base_mirna_weight_sum,
                    site_overlap_mode=site_overlap_mode,
                    post_binding_efficacy_mode=post_binding_efficacy_mode,
                    masked_target_mirnas=masked_target_mirnas,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=user_site_aff_overrides,
                    include_match_rows=False,
                    point_prediction_only=True,
                    skip_cf_sites=True,
                    skip_isoform_bounds_and_alloc=True,
                    skip_per_mirna_gene_maps=True,
                    apo_ago2_turnover_ratio=apo_turn_s2,
                    cds_decoy_demand_fraction=cds_decoy_s2,
                    nonconserved_seed_sponge_fraction=seed_sponge_s2,
                    precomputed_mrna_profile_and_ranks=precomp_stab_mrna,
                    tissue_code=str(state.get("tissue") or "") or None,
                    local_accessibility_mode=str(eff_cfg_step2.get("localAccessibilityMode") or "off"),
                    cds_sponge_overlap_mode=cds_sponge_overlap_mode_s2,
                    initial_f_free_by_guide=warm_ff_dose,
                )
                d_eq_g = d_sim.get("per_guide_equilibrium") or {}
                if d_eq_g:
                    warm_ff_dose = {
                        str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                        for mk, vk in d_eq_g.items()
                        if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
                    } or warm_ff_dose
                d_s1, _, _, _ = _ec.apply_correction_for_data_b(
                    d_sim["expression_rows"],
                    correction_r,
                    data_a,
                    matched_data_a=matched_data_a if matched_data_a else None,
                    corrected_virtual_mrna_a=corrected_virtual_mrna_a,
                    repression_data_a=repression_data_a if repression_data_a else None,
                )
                if tf_cascade_eta > 0.0:
                    # Fast O(K * G) BLAS TF cascade propagation without 5-channel counterfactual re-decomposition on stability grid (`E-03`)
                    d_prim_fc = {
                        str(r["Gene_Symbol"]): (
                            float(r["log2_fold_change"])
                            if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
                            else 0.0
                        )
                        for r in d_s1
                    }
                    d_dt_shares = (
                        {
                            g_dt: max(0.0, min(1.0, float((candidate_meta_by_gene.get(g_dt) or {}).get("mean_isoform_ratio", 1.0))))
                            for g_dt in direct_target_genes
                        }
                        if candidate_meta_by_gene
                        else None
                    )
                    d_casc_delta, _, _ = _ec.propagate_tf_cascade(
                        db_path,
                        d_prim_fc,
                        baseline_tpm,
                        direct_target_genes,
                        tf_cascade_eta,
                        tf_control_mode=tf_cascade_control,
                        direct_target_shares=d_dt_shares,
                        masked_tf_drivers=masked_tf_drivers_pert,
                        conn=conn,
                    )
                    dose_lfc_maps[d_occ] = at_time(d_prim_fc, d_casc_delta)
                else:
                    dose_lfc_maps[d_occ] = at_time({
                        str(r["Gene_Symbol"]): (
                            float(r["log2_fold_change"])
                            if isinstance(r["log2_fold_change"], (int, float)) and math.isfinite(float(r["log2_fold_change"]))
                            else 0.0
                        )
                        for r in d_s1
                    })
            d_min_key = eval_dose_grid[0]
            d_max_key = eval_dose_grid[-1]
            map_5 = dose_lfc_maps.get(0.05, dose_lfc_maps[d_min_key])
            map_50 = dose_lfc_maps.get(0.50, dose_lfc_maps[d_max_key])
            shifted_cnt = 0
            shifted_sign_ok = 0
            dt_shifted_cnt = 0
            dt_sign_ok = 0
            nondt_up_cnt = 0
            nondt_up_ok = 0
            interior_dose_flip_cnt = 0
            flip_by_interval: Counter[str] = Counter()
            scale_ratios: list[float] = []
            expr_genes_dose: list[str] = []
            vec_5: list[float] = []
            vec_50: list[float] = []
            for row in data_b_rows:
                g = str(row["Gene_Symbol"])
                p_lfc = (
                    float(row["log2_fold_change"])
                    if isinstance(row["log2_fold_change"], (int, float)) and math.isfinite(float(row["log2_fold_change"]))
                    else 0.0
                )
                g_curve = [float(dose_lfc_maps[d_k].get(g, p_lfc)) for d_k in eval_dose_grid]
                l5 = float(map_5.get(g, p_lfc))
                l50 = float(map_50.get(g, p_lfc))
                d_lo = min(g_curve)
                d_hi = max(g_curve)
                flip_iv = ""
                for idx_d in range(len(eval_dose_grid) - 1):
                    v_a_d = g_curve[idx_d]
                    v_b_d = g_curve[idx_d + 1]
                    if (v_a_d > 1e-5 and v_b_d < -1e-5) or (v_a_d < -1e-5 and v_b_d > 1e-5):
                        flip_iv = f"[{eval_dose_grid[idx_d]:.2f}, {eval_dose_grid[idx_d + 1]:.2f}]"
                        flip_by_interval[flip_iv] += 1
                        break
                if not flip_iv and d_lo < -1e-5 and d_hi > 1e-5:
                    flip_iv = f"[{d_min_key:.2f}, {d_max_key:.2f}]"
                    flip_by_interval[flip_iv] += 1
                if flip_iv:
                    interior_dose_flip_cnt += 1
                if abs(p_lfc) > 1e-4:
                    sign_ok = bool((d_lo > 1e-5 and d_hi > 1e-5) or (d_lo < -1e-5 and d_hi < -1e-5))
                    shifted_cnt += 1
                    if sign_ok:
                        shifted_sign_ok += 1
                    if g in direct_target_genes:
                        dt_shifted_cnt += 1
                        if sign_ok:
                            dt_sign_ok += 1
                        if abs(l5) >= 0.005:
                            scale_ratios.append(abs(l50) / abs(l5))
                    elif p_lfc > 1e-4:
                        nondt_up_cnt += 1
                        if sign_ok:
                            nondt_up_ok += 1
                else:
                    sign_ok = not (d_lo < -1e-4 and d_hi > 1e-4)
                row["dose_min_log2fc"] = round(d_lo, 6)
                row["dose_max_log2fc"] = round(d_hi, 6)
                row["dose_sign_consistent"] = sign_ok
                row["dose_sign_flip_interval"] = flip_iv
                if float(row.get("dataA_tpm", 0.0)) > 0.0:
                    expr_genes_dose.append(g)
                    vec_5.append(l5)
                    vec_50.append(l50)
            sp_5_50 = _ec._spearman_corr_pure(vec_5, vec_50)
            adj_spearmans: list[float] = []
            dn_sets_by_d: dict[float, set[str]] = {}
            up_sets_by_d: dict[float, set[str]] = {}
            for idx_d, d_k in enumerate(eval_dose_grid):
                mp_d = dose_lfc_maps[d_k]
                dn_sets_by_d[d_k] = {
                    g for g, _v in sorted(((g, mp_d.get(g, 0.0)) for g in expr_genes_dose if mp_d.get(g, 0.0) < -1e-5), key=lambda x: (x[1], x[0]))[:20]
                }
                up_sets_by_d[d_k] = {
                    g for g, _v in sorted(((g, mp_d.get(g, 0.0)) for g in expr_genes_dose if mp_d.get(g, 0.0) > 1e-5), key=lambda x: (-x[1], x[0]))[:20]
                }
                if idx_d + 1 < len(eval_dose_grid):
                    mp_nx = dose_lfc_maps[eval_dose_grid[idx_d + 1]]
                    sp_adj = _ec._spearman_corr_pure(
                        [mp_d.get(g, 0.0) for g in expr_genes_dose],
                        [mp_nx.get(g, 0.0) for g in expr_genes_dose],
                    )
                    if sp_adj is not None:
                        adj_spearmans.append(sp_adj)

            dn_5 = dn_sets_by_d.get(0.05, dn_sets_by_d[d_min_key])
            dn_50 = dn_sets_by_d.get(0.50, dn_sets_by_d[d_max_key])
            up_5 = up_sets_by_d.get(0.05, up_sets_by_d[d_min_key])
            up_50 = up_sets_by_d.get(0.50, up_sets_by_d[d_max_key])
            dn_5_50 = dn_5 & dn_50
            up_5_50 = up_5 & up_50
            dn_all_grid = set.intersection(*(dn_sets_by_d[d_k] for d_k in eval_dose_grid)) if eval_dose_grid else set()
            up_all_grid = set.intersection(*(up_sets_by_d[d_k] for d_k in eval_dose_grid)) if eval_dose_grid else set()
            for row in data_b_rows:
                g = str(row["Gene_Symbol"])
                row["dose_top20_down_stable_5_to_50"] = bool(g in dn_5_50)
                row["dose_top20_up_stable_5_to_50"] = bool(g in up_5_50)
                row["dose_top20_stable"] = (
                    bool(g in dn_5_50) if direction == "up" else (bool(g in up_5_50) if direction == "down" else False)
                )
                row["dose_top20_all_grid"] = (
                    bool(g in dn_all_grid) if direction == "up" else (bool(g in up_all_grid) if direction == "down" else False)
                )
            jacc_dn = (len(dn_5_50) / len(dn_5 | dn_50)) if (dn_5 or dn_50) else 1.0
            jacc_up = (len(up_5_50) / len(up_5 | up_50)) if (up_5 or up_50) else 1.0
            scale_ratios_sorted = sorted(scale_ratios)
            med_scale = (
                scale_ratios_sorted[len(scale_ratios_sorted) // 2]
                if scale_ratios_sorted
                else None
            )
            top20_stable_cnt = len(dn_5_50) if direction == "up" else len(up_5_50)
            top20_all_grid_cnt = len(dn_all_grid) if direction == "up" else len(up_all_grid)
            dt_sign_pct = round(100.0 * dt_sign_ok / dt_shifted_cnt, 2) if dt_shifted_cnt > 0 else 100.0
            # Compute Emergent Specificity Sweet-Spot Share across evaluated dose grid (zero extra solves!)
            best_sw_share_pct = round(float(occupancy) * 100.0, 1)
            best_sw_idx = -1e9
            for d_sh in eval_dose_grid:
                m_grid = dose_lfc_maps.get(d_sh) or {}
                if direction == "up":
                    d_vals_g = sorted([max(0.0, -v) for gk, v in m_grid.items() if gk in direct_target_genes], reverse=True)
                    h_vals_g = sorted([max(0.0, v) for gk, v in m_grid.items() if gk not in direct_target_genes], reverse=True)
                else:
                    d_vals_g = sorted([max(0.0, v) for gk, v in m_grid.items() if gk in direct_target_genes], reverse=True)
                    h_vals_g = sorted([max(0.0, -v) for gk, v in m_grid.items() if gk not in direct_target_genes], reverse=True)
                kd_g = max(1, math.ceil(0.25 * len(d_vals_g))) if d_vals_g else 1
                kh_g = min(len(h_vals_g), max(5, math.ceil(0.05 * len(h_vals_g)))) if h_vals_g else 1
                ed_g = (math.fsum(d_vals_g[:kd_g]) / kd_g) if d_vals_g else 0.0
                eh_g = (math.fsum(h_vals_g[:kh_g]) / kh_g) if h_vals_g else 0.0
                sw_v = ed_g - eh_g
                if sw_v > best_sw_idx:
                    best_sw_idx = sw_v
                    best_sw_share_pct = round(float(d_sh) * 100.0, 1)
            dose_range_stability = {
                "applicable": True,
                "postPerturbationLoadingMeasured": False,
                "postPerturbationAgo2IpProvenance": None,
                "evaluatedPoolShareRange": [d_min_key, d_max_key],
                "evaluatedDoseGridShares": eval_dose_grid,
                "evaluatedDosePointCount": len(eval_dose_grid),
                "nominalPoolShare": occupancy,
                "recommendedSweetSpotSharePct": best_sw_share_pct,
                "specificityIndexAtSweetSpotLog2FC": round(max(0.0, best_sw_idx), 4),
                "specificityRegimeLabel": (
                    "optimal_specificity_window" if abs(float(occupancy) * 100.0 - best_sw_share_pct) <= 10.5 else "review_hijack_tradeoff"
                ),
                "shiftedGeneCount": shifted_cnt,
                "shiftedGeneSignConsistentPct": round(100.0 * shifted_sign_ok / shifted_cnt, 2) if shifted_cnt > 0 else 100.0,
                "directTargetsEvaluated": dt_shifted_cnt,
                "signConsistentDirectTargets": dt_sign_ok,
                "directTargetSignConsistentPct": dt_sign_pct,
                "signConsistentDirectPct": dt_sign_pct,
                "nonTargetDerepressedSignConsistentPct": round(100.0 * nondt_up_ok / nondt_up_cnt, 2) if nondt_up_cnt > 0 else 100.0,
                "interiorSignFlipGeneCount": interior_dose_flip_cnt,
                "signFlipByDoseInterval": dict(sorted(flip_by_interval.items())),
                "spearmanRankCorrelation_5pct_vs_50pct": round(sp_5_50, 6) if sp_5_50 is not None else None,
                "minAdjacentSpearmanRankCorrelation": round(min(adj_spearmans), 6) if adj_spearmans else None,
                "top20DownregulatedJaccard_5pct_vs_50pct": round(jacc_dn, 4),
                "top20UpregulatedJaccard_5pct_vs_50pct": round(jacc_up, 4),
                "top20StableAcross5To50Count": top20_stable_cnt,
                "top20StableAcrossAllGridPointsCount": top20_all_grid_cnt,
                "top20DownregulatedAllGridCount": len(dn_all_grid),
                "top20UpregulatedAllGridCount": len(up_all_grid),
                "top20DownregulatedGenes_5_and_50": sorted(dn_5_50),
                "top20UpregulatedGenes_5_and_50": sorted(up_5_50),
                "medianEffectScaleRatio_50pct_over_5pct": round(med_scale, 4) if med_scale is not None else None,
                "magnitudeIdentifiabilityNote": (
                    "Post-perturbation AGO2 loading share is unmeasured; rank/sign stability is evaluated across "
                    f"{len(eval_dose_grid)} grid points {eval_dose_grid}, whereas absolute log2FC scale shifts monotonically with loaded pool share."
                ),
            }
        else:
            for row in data_b_rows:
                p_lfc = (
                    float(row["log2_fold_change"])
                    if isinstance(row["log2_fold_change"], (int, float)) and math.isfinite(float(row["log2_fold_change"]))
                    else 0.0
                )
                row["dose_min_log2fc"] = round(p_lfc, 6)
                row["dose_max_log2fc"] = round(p_lfc, 6)
                row["dose_sign_consistent"] = True
                row["dose_sign_flip_interval"] = ""
                row["dose_top20_down_stable_5_to_50"] = None
                row["dose_top20_up_stable_5_to_50"] = None
                row["dose_top20_stable"] = None
                row["dose_top20_all_grid"] = None

        # Synchronize `mechanism_class`, `changed_1_5x_rows`, `changed_2_0x_rows`, and `validation_recommendations`
        changed_1_5x_rows, changed_2_0x_rows, validation_recommendations = _ec._reclassify_and_rebuild_perturbation_tables(
            data_b_rows,
            direct_target_genes=direct_target_genes,
            direction_of_perturbation=direction,
            active_tf_drivers=list(validation_recommendations.get("activeTfDrivers") or []),
            recompute_mechanism_from_channels=bool(recomputed_cf_channels or assay_hours_s2 is not None),
            attribution_unidentifiable=(
                counterfactual_equilibrium_summary.get("finiteBaselineAndPostSupplyIdentifiable") is False
                or float(counterfactual_equilibrium_summary.get("maxEndpointLoadedAgo2ErrorPerMrna", 0.0)) > 1e-8
            ),
        )

        total_base_w = math.fsum(val for val in base_weights.values() if val > 0)
        perturbed_base_w = math.fsum(max(0.0, base_weights.get(m, 0.0)) for m in perturbed_members)
        baseline_pool_share = (perturbed_base_w / total_base_w) if total_base_w > 0 else 0.0

        total_variant = math.fsum(val for val in variant_weights.values() if val > 0)
        perturbed_variant = math.fsum(max(0.0, variant_weights.get(m, 0.0)) for m in perturbed_members)
        post_pool_share = (perturbed_variant / total_variant) if total_variant > 0 else 0.0

        active_by_m = {str(k): int(v) for k, v in simulation.get("active_counts_by_mirna", {}).items() if int(v) > 0}
        base_active_clean = {str(k): int(v) for k, v in base_active_by_m.items() if int(v) > 0}
        matched_by_m = simulation.get("matched_counts_by_mirna", {})
        total_active_mols = int(simulation["summary"]["activeMirnaMolecules"])
        total_matched_pairs = int(simulation["summary"]["matchedPairs"])
        baseline_perturbed_active_mols = sum(int(base_active_clean.get(m, 0)) for m in perturbed_members)
        perturbed_active_mols = sum(int(active_by_m.get(m, 0)) for m in perturbed_members)
        delta_active_mols = perturbed_active_mols - baseline_perturbed_active_mols
        perturbed_matched_mols = sum(int(matched_by_m.get(m, 0)) for m in perturbed_members)
        realized_active_ago2_share = (perturbed_active_mols / total_active_mols) if total_active_mols > 0 else 0.0
        realized_matched_risc_share = (perturbed_matched_mols / total_matched_pairs) if total_matched_pairs > 0 else 0.0

        matching_mode_str = eff_matching_mode
        per_guide_eq_b: dict[str, dict[str, float]] = simulation.get("per_guide_equilibrium") or {}
        if matching_mode_str in {
            "continuous_langmuir",
            "loading_competition_only",
            "target_depletion_only",
            "no_competition",
        }:
            all_w_keys = set(base_weights) | set(variant_weights)
            weights_unchanged = all(
                abs(max(0.0, float(variant_weights.get(mk, 0.0))) - max(0.0, float(base_weights.get(mk, 0.0)))) <= 1e-12
                for mk in all_w_keys
            )
            loaded_eq_unchanged = True
            if per_guide_eq_a or per_guide_eq_b:
                loaded_eq_unchanged = all(
                    abs(
                        float((per_guide_eq_b.get(mk) or {}).get("loadedAgo2PerMrna", 0.0))
                        - float((per_guide_eq_a.get(mk) or {}).get("loadedAgo2PerMrna", 0.0))
                    )
                    <= 1e-12
                    for mk in (set(per_guide_eq_a) | set(per_guide_eq_b))
                )
            access_unchanged = True
            if target_accessible_fractions:
                access_unchanged = all(
                    abs(float(target_accessible_fractions.get(mk, 1.0)) - 1.0) <= 1e-12
                    or max(0.0, float(variant_weights.get(mk, 0.0))) <= 1e-12
                    for mk in target_accessible_fractions
                )
            active_pool_unchanged = weights_unchanged and loaded_eq_unchanged and access_unchanged
        else:
            access_unchanged = True
            if target_accessible_fractions:
                access_unchanged = all(
                    abs(float(target_accessible_fractions.get(mk, 1.0)) - 1.0) <= 1e-12
                    or int(base_active_clean.get(mk, 0)) <= 0
                    for mk in target_accessible_fractions
                )
            active_pool_unchanged = (active_by_m == base_active_clean) and access_unchanged

        # Per-guide and channel-aggregated physical AGO2 deltas (loaded, sequestered, accessible, free, bound) (Item ①)
        pert_set_phys = set(perturbed_members)
        sib_set_phys = set(family_members) - pert_set_phys
        channel_physical_deltas: dict[str, dict[str, float]] = {
            ch: {
                "loadedAgo2DataA": 0.0,
                "loadedAgo2DataB": 0.0,
                "deltaLoadedAgo2PerMrna": 0.0,
                "sequesteredAgo2DataA": 0.0,
                "sequesteredAgo2DataB": 0.0,
                "deltaSequesteredAgo2PerMrna": 0.0,
                "accessibleAgo2DataA": 0.0,
                "accessibleAgo2DataB": 0.0,
                "deltaAccessibleAgo2PerMrna": 0.0,
                "freeAgo2DataA": 0.0,
                "freeAgo2DataB": 0.0,
                "deltaFreeAgo2PerMrna": 0.0,
                "boundAgo2DataA": 0.0,
                "boundAgo2DataB": 0.0,
                "deltaBoundAgo2PerMrna": 0.0,
            }
            for ch in ("perturbed", "sibling", "other", "total")
        }
        per_guide_physical_deltas_all: list[dict[str, Any]] = []
        for m_k in sorted(set(per_guide_eq_a) | set(per_guide_eq_b)):
            eq_a = per_guide_eq_a.get(m_k) or {}
            eq_b = per_guide_eq_b.get(m_k) or {}
            la = float(eq_a.get("loadedAgo2PerMrna", 0.0))
            lb = float(eq_b.get("loadedAgo2PerMrna", 0.0))
            sa = float(eq_a.get("sequesteredAgo2PerMrna", 0.0))
            sb = float(eq_b.get("sequesteredAgo2PerMrna", 0.0))
            aa = float(eq_a.get("accessibleAgo2PerMrna", la))
            ab = float(eq_b.get("accessibleAgo2PerMrna", lb))
            fa = float(eq_a.get("freeAgo2PerMrna", 0.0))
            fb = float(eq_b.get("freeAgo2PerMrna", 0.0))
            ba = float(eq_a.get("boundAgo2PerMrna", 0.0))
            bb = float(eq_b.get("boundAgo2PerMrna", 0.0))
            ch_k = "perturbed" if m_k in pert_set_phys else ("sibling" if m_k in sib_set_phys else "other")
            for dst_ch in (ch_k, "total"):
                cdict = channel_physical_deltas[dst_ch]
                cdict["loadedAgo2DataA"] += la
                cdict["loadedAgo2DataB"] += lb
                cdict["deltaLoadedAgo2PerMrna"] += lb - la
                cdict["sequesteredAgo2DataA"] += sa
                cdict["sequesteredAgo2DataB"] += sb
                cdict["deltaSequesteredAgo2PerMrna"] += sb - sa
                cdict["accessibleAgo2DataA"] += aa
                cdict["accessibleAgo2DataB"] += ab
                cdict["deltaAccessibleAgo2PerMrna"] += ab - aa
                cdict["freeAgo2DataA"] += fa
                cdict["freeAgo2DataB"] += fb
                cdict["deltaFreeAgo2PerMrna"] += fb - fa
                cdict["boundAgo2DataA"] += ba
                cdict["boundAgo2DataB"] += bb
                cdict["deltaBoundAgo2PerMrna"] += bb - ba
            per_guide_physical_deltas_all.append(
                {
                    "mirna": m_k,
                    "channel": ch_k,
                    "loadedAgo2DataA": round(la, 12),
                    "loadedAgo2DataB": round(lb, 12),
                    "deltaLoadedAgo2PerMrna": round(lb - la, 12),
                    "sequesteredAgo2DataA": round(sa, 12),
                    "sequesteredAgo2DataB": round(sb, 12),
                    "deltaSequesteredAgo2PerMrna": round(sb - sa, 12),
                    "accessibleAgo2DataA": round(aa, 12),
                    "accessibleAgo2DataB": round(ab, 12),
                    "deltaAccessibleAgo2PerMrna": round(ab - aa, 12),
                    "freeAgo2DataA": round(fa, 12),
                    "freeAgo2DataB": round(fb, 12),
                    "deltaFreeAgo2PerMrna": round(fb - fa, 12),
                    "boundAgo2DataA": round(ba, 12),
                    "boundAgo2DataB": round(bb, 12),
                    "deltaBoundAgo2PerMrna": round(bb - ba, 12),
                }
            )
        for ch_k, cdict in list(channel_physical_deltas.items()):
            channel_physical_deltas[ch_k] = {k: round(v, 12) for k, v in cdict.items()}
        channel_physical_deltas["perturbed_mirna"] = dict(channel_physical_deltas["perturbed"])
        channel_physical_deltas["sibling_family"] = dict(channel_physical_deltas["sibling"])
        channel_physical_deltas["other_endogenous_mirnas"] = dict(channel_physical_deltas["other"])
        per_guide_physical_deltas_all.sort(
            key=lambda x: (
                0 if x["channel"] == "perturbed" else (1 if x["channel"] == "sibling" else 2),
                -abs(float(x["deltaBoundAgo2PerMrna"])),
                -abs(float(x["deltaLoadedAgo2PerMrna"])),
                str(x["mirna"]),
            )
        )
        per_guide_physical_deltas = per_guide_physical_deltas_all[:50]

        if active_pool_unchanged:
            if preset_mode == "no_change" or direction == "unchanged":
                perturbation_status = "zero_effective_perturbation_no_change"
            elif direction == "down" and (
                baseline_perturbed_active_mols == 0 or perturbed_base_w <= 1e-12
            ):
                perturbation_status = "zero_effective_perturbation_already_absent"
            elif direction == "up" and total_active_mols > 0 and baseline_perturbed_active_mols >= total_active_mols:
                perturbation_status = "zero_effective_perturbation_compositional_ceiling"
                extra_warnings.insert(
                    0,
                    f"モデル摂動ゼロ診断 [zero_effective_perturbation_compositional_ceiling]: 操作対象 ({', '.join(perturbed_members[:3])}) は"
                    f"基準時点で既に活性AGO2プールの100% ({baseline_perturbed_active_mols}/{total_active_mols}分子) を占めているため、"
                    "固定総数への再配分では倍率操作後の実効活性分子数が変化しません (Δactive = 0)。"
                    "これは『生物学的に効果がない』のではなく『組成固定モデル上の実効摂動がゼロ』であることを示します"
                    "（絶対量比の変動は stoichiometryRatio / maxMirnaMolecules で評価してください）。",
                )
            else:
                perturbation_status = "zero_effective_perturbation_discretization_step"
                extra_warnings.insert(
                    0,
                    f"モデル摂動ゼロ診断 [zero_effective_perturbation_discretization_step]: 指定された摂動後も活性AGO2分子の配分が変化しませんでした "
                    f"(基準 {baseline_perturbed_active_mols}分子 -> 処置後 {perturbed_active_mols}分子, Δactive = 0)。",
                )
        else:
            perturbation_status = "effective_perturbation_realized"

        if matching_mode_str in _ec.CONTINUOUS_MATCHING_MODES:
            c_ago2_per_mrna = float(eff_max_mirna) / max(1.0, float(eff_max_mrna))
            loaded_tot_a = float(channel_physical_deltas["total"]["loadedAgo2DataA"])
            loaded_tot_b = float(channel_physical_deltas["total"]["loadedAgo2DataB"])
            loaded_pert_a = float(channel_physical_deltas["perturbed"]["loadedAgo2DataA"])
            loaded_pert_b = float(channel_physical_deltas["perturbed"]["loadedAgo2DataB"])
            cellular_occ_a = (loaded_tot_a / c_ago2_per_mrna) if c_ago2_per_mrna > 0.0 else 0.0
            cellular_occ_b = (loaded_tot_b / c_ago2_per_mrna) if c_ago2_per_mrna > 0.0 else 0.0
            pert_total_loaded_share_a = (loaded_pert_a / loaded_tot_a) if loaded_tot_a > 0.0 else baseline_pool_share
            pert_total_loaded_share_b = (loaded_pert_b / loaded_tot_b) if loaded_tot_b > 0.0 else post_pool_share
            pert_share_of_total_ago2_b = (loaded_pert_b / c_ago2_per_mrna) if c_ago2_per_mrna > 0.0 else 0.0
        else:
            c_ago2_mols = max(1, int(eff_max_mirna))
            tot_act_a = max(1, sum(base_active_clean.values()))
            cellular_occ_a = float(sum(base_active_clean.values())) / float(c_ago2_mols)
            cellular_occ_b = float(total_active_mols) / float(c_ago2_mols)
            pert_total_loaded_share_a = float(baseline_perturbed_active_mols) / float(tot_act_a)
            pert_total_loaded_share_b = realized_active_ago2_share
            pert_share_of_total_ago2_b = float(perturbed_active_mols) / float(c_ago2_mols)

        unpert_w_a = max(0.0, total_base_w - perturbed_base_w)
        unpert_w_b = max(0.0, total_variant - perturbed_variant)
        if unpert_w_a > 1e-15:
            endo_dilution_kappa = unpert_w_b / unpert_w_a
        else:
            endo_dilution_kappa = 0.0 if (direction == "up" and preset_mode in {"mimic_occupancy", "lentiviral_occupancy", "cluster_occupancy"}) else 1.0
        endo_ret_share_b = min(
            pert_total_loaded_share_b,
            (endo_dilution_kappa * perturbed_base_w / total_variant) if total_variant > 0.0 else 0.0,
        )
        if direction == "up":
            if post_ip_prov is not None and post_ip_prov.get("observedExogenousAddedShare") is not None:
                exo_added_share_b = float(post_ip_prov["observedExogenousAddedShare"])
                endo_ret_share_b = max(0.0, pert_total_loaded_share_b - exo_added_share_b)
            else:
                exo_added_share_b = max(0.0, pert_total_loaded_share_b - endo_ret_share_b)
        else:
            exo_added_share_b = 0.0
            endo_ret_share_b = pert_total_loaded_share_b

        perturbation_realization = {
            "perturbationStatus": perturbation_status,
            "effectivePerturbationRealized": not active_pool_unchanged,
            "postPerturbationLoadingMeasured": post_loading_measured,
            "postPerturbationAgo2IpProvenance": post_ip_prov,
            "baselinePoolWeightShare": round(baseline_pool_share, 6),
            "postPerturbationPoolWeightShare": round(post_pool_share, 6),
            "baselinePerturbedLoadedShare": round(pert_total_loaded_share_a, 6),
            "perturbedGuideTotalLoadedShare": round(pert_total_loaded_share_b, 6),
            "endogenousRetainedGuideShare": round(endo_ret_share_b, 6),
            "exogenousAddedGuideShare": round(exo_added_share_b, 6),
            "cellularAgo2OccupancyFractionDataA": round(cellular_occ_a, 6),
            "cellularAgo2OccupancyFractionDataB": round(cellular_occ_b, 6),
            "perturbedGuideShareOfTotalCellularAgo2DataB": round(pert_share_of_total_ago2_b, 6),
            "baselineActiveMolecules": baseline_perturbed_active_mols,
            "perturbedActiveMolecules": perturbed_active_mols,
            "deltaActiveMolecules": delta_active_mols,
            "totalActiveMolecules": total_active_mols,
            "perturbedMatchedMolecules": perturbed_matched_mols,
            "ago2PoolMode": ago2_pool_mode,
        }

        if (
            direction == "up"
            and target_coverage_status == "predicted_with_expressed_targets"
            and perturbed_active_mols >= 25
            and (perturbed_active_mols - perturbed_matched_mols) / perturbed_active_mols >= 0.35
        ):
            unmatched_pct = (perturbed_active_mols - perturbed_matched_mols) / perturbed_active_mols * 100.0
            extra_warnings.append(
                f"未結合活性AGO2診断: 操作鎖の活性AGO2分子 ({perturbed_active_mols}分子; 活性プール内 {realized_active_ago2_share * 100:.1f}%) のうち "
                f"{unmatched_pct:.1f}% が発現標的の飽和により未結合のまま稼働枠を占有しています（実効結合RISC内シェア {realized_matched_risc_share * 100:.1f}%）。"
            )

        closure_gamma = float(data_b_rows[0]["compositional_closure_gamma"]) if data_b_rows else 1.0
        closure_log2_offset = math.log2(closure_gamma) if closure_gamma > 0 else 0.0

        unchanged_count = sum(1 for row in data_b_rows if row["direction"] == "unchanged")
        mol_changed_count = len(data_b_rows) - unchanged_count

        slug = _ec.safe_slug(canonical)
        locus_slug = ("_" + _ec.safe_slug("-".join(str(loc["locusId"]) for loc in deleted_loci_info))) if deleted_loci_info else ""
        scope_tag = "_family" if perturb_family else ("_cluster" if cluster_id else "")
        tf_slug = f"_tf-{_ec.safe_slug(tf_cascade_mode)}" if tf_cascade_eta > 0 else ""
        run_prefix = f"perturbation_{slug}{locus_slug}{scope_tag}_{preset_code}{tf_slug}_{option_run_id}"
        file_1_5x = f"{run_prefix}_changed_1_5x.csv"
        file_2_0x = f"{run_prefix}_changed_2_0x.csv"
        file_data_b = f"{run_prefix}_data_b.csv"

        val_tier_pert = (
            "exploratory_unvalidated"
            if (tf_cascade_eta > 0.0 or close_site_interaction_mode == "proximate_cooperative")
            else ("mechanistic_post_hoc" if post_loading_measured else "validated_core")
        )
        # Fetch guide sequence, endogenous human 7mer seeds, & adopted physical site coordinates while `conn` is open (`P4-03`, `D-01`, `D-02`)
        all_mirna_seqs_card = _ec.get_cached_mirna_sequences_by_canonical(conn, pinned_db_hash)
        perturbed_guide_seq_card: str | None = all_mirna_seqs_card.get(canonical)
        endo_human_seeds_card: set[str] = {
            sq[1:8] for sq in all_mirna_seqs_card.values() if len(sq) >= 8
        }
        card_cand_gene = (
            _ec.normalize_gene_symbol(str(payload.get("_inMemoryTargetGene") or ""))
            or (changed_1_5x_rows[0]["Gene_Symbol"] if changed_1_5x_rows else (sorted(direct_target_genes)[0] if direct_target_genes else ""))
        )
        card_site_records: list[dict[str, Any]] = []
        if card_cand_gene and _pinned_bundle.get("has_sites"):
            raw_card_recs, _ = _ec._resolve_canonical_guide_gene_db_site_records(
                _pinned_bundle, canonical, families, str(card_cand_gene)
            )
            for cr_i in raw_card_recs[:6]:
                card_site_records.append(
                    {
                        "transcript_id": str(cr_i[1] or ""),
                        "utr_start": int(cr_i[2] or 0),
                        "utr_end": int(cr_i[3] or 0),
                        "site_type": str(cr_i[4] or "8mer"),
                        "context_score": float(cr_i[5]) if cr_i[5] is not None else None,
                        "predicted_ln_kd": float(cr_i[9]) if cr_i[9] is not None else None,
                    }
                )
        inference_timing_mode = (
            "post_perturbation_ago2_ip_explanatory" if post_loading_measured else "pre_perturbation_predictive"
        )
        provenance_obj, prov_filename = _ec.build_option_provenance(
            db_path,
            results_root,
            state,
            "mirna_perturbation",
            option_run_id,
            {
                "mirna": canonical,
                "effect": preset_code,
                "mode": preset_mode,
                "perturbationStage": perturbation_stage,
                "inferenceTimingMode": inference_timing_mode,
                "validationMaturityTier": val_tier_pert,
                "targetAccessibleFractions": target_accessible_fractions,
                "direction": direction,
                "multiplier": multiplier,
                "occupancy": occupancy,
                "perturbFamily": perturb_family,
                "requestedLocusId": raw_locus_id,
                "deletedPrecursorLoci": [loc["locusId"] for loc in deleted_loci_info],
                "locusShare": parsed_locus_share,
                "locusShareMode": locus_share_mode,
                "locusContributionDiagnostics": locus_diagnostics,
                "perArmRetention": per_arm_retention,
                "utrUsageMode": utr_usage_mode,
                "isoformCooccurrenceAssumption": eff_iso_assumption,
                "continuousSurvivalFormula": continuous_survival_formula,
                "coupledKineticCalibrationMode": coupled_kinetic_calibration_mode,
                "postBindingEfficacyMode": post_binding_efficacy_mode,
                "maskedTargetMirnas": sorted(masked_target_mirnas) if masked_target_mirnas else [],
                "effectiveModelConfig": eff_cfg_step2,
                "effectiveModelConfigHash": eff_hash_step2,
                "executedEffectiveModelConfigHash": eff_hash_step2,
                "savedBaselineModelConfigHash": saved_hash_a,
                "baselineRecomputedForModelOverride": bool(needs_recompute_a),
                "legacyAgo2IpBaselineReconstructed": legacy_ago2_ip_reconstructed,
                "overriddenModelConfigFields": overridden_cfg_fields,
                "closeSiteInteractionMode": close_site_interaction_mode,
                "realizedSiteOverlapMode": eff_ov_for_cf,
                "stericExclusionGapNt": eff_steric_gap_for_cf,
                "unindexedGuideBackgroundSinkCapacity": unindexed_guide_bg_sink,
                "unindexedGuideBackgroundSinkMode": unindexed_guide_bg_sink_mode,
                "counterfactualEquilibriumMode": cf_equilibrium_mode,
                "postPerturbationLoadingMeasured": post_loading_measured,
                "postPerturbationAgo2IpProvenance": post_ip_prov,
                "attributionDefinition": (
                    "counterfactual_potential_outcomes_survival_log2fc; "
                    "delta_rep_* columns retain proportional_allocation_of_total_degradation"
                ),
                "tfCascadeMode": tf_cascade_mode,
                "tfCascadeEta": round(tf_cascade_eta, 4),
                "tfCascadeControl": tf_cascade_control,
                "assayDurationHours": assay_hours_s2,
                "candidateTableEffectLayer": candidate_table_effect_layer,
                "calibrationCoefficientProvenance": _ec.CALIBRATION_COEFFICIENT_PROVENANCE,
                "sidecarProvenanceSummary": sidecar_atlas_s2.summarize_provenance(),
            },
            conn=conn,
            db_content_hash=pinned_db_hash,
            executed_effective_config_hash=eff_hash_step2,
            validation_maturity_tier=val_tier_pert,
            write_disk=not bool(payload.get("skipDiskCsv") or payload.get("_skipDiskCsv")),
        )

    uncertain_gene_symbols_set = {
        str(ug.get("Gene_Symbol"))
        for ug in (isoform_cooccurrence_summary.get("topAmbiguousGenes") or ())
        if isinstance(ug, dict) and ug.get("Gene_Symbol")
    }
    for r_db_u in data_b_rows:
        s_st_u = str(r_db_u.get("isoform_sign_status") or "")
        c_st_u = str(r_db_u.get("isoform_candidate_1_5x_status") or "")
        if (
            s_st_u in {"sign_flip_confirmed", "unresolved"}
            or c_st_u
            in {
                "threshold_1_5x_flip_confirmed",
                "affinity_assumption_dependent",
                "utr_share_assumption_dependent",
                "joint_utr_and_affinity_assumption_dependent",
                "undetermined_unbounded_affinity_space",
                "undetermined_joint_utr_affinity_space",
                "unresolved",
            }
        ):
            uncertain_gene_symbols_set.add(str(r_db_u.get("Gene_Symbol")))
    data_b_by_gene_map = {str(r_u.get("Gene_Symbol")): r_u for r_u in data_b_rows}
    uncertain_gene_rows_out = [
        data_b_by_gene_map[g_u]
        for g_u in sorted(
            uncertain_gene_symbols_set,
            key=lambda g_k: (
                0 if str(data_b_by_gene_map.get(g_k, {}).get("isoform_sign_status")) == "sign_flip_confirmed" else 1,
                -abs(
                    float(data_b_by_gene_map.get(g_k, {}).get("isoform_outer_max_log2fc") or 0.0)
                    - float(data_b_by_gene_map.get(g_k, {}).get("isoform_outer_min_log2fc") or 0.0)
                ),
                g_k,
            ),
        )
        if g_u in data_b_by_gene_map
    ][:50]

    jw_map_csv = isoform_cooccurrence_summary.get("jointSignAndAffinityWitnessesByGene") or {}
    all_amb_w_map = isoform_cooccurrence_summary.pop("_allAmbiguousWitnessesByGene", None) or {}
    for r_db_w in data_b_rows:
        g_w = str(r_db_w.get("Gene_Symbol") or "")
        w_obj = jw_map_csv.get(g_w) or all_amb_w_map.get(g_w)
        if isinstance(w_obj, dict):
            w_min_ov = (w_obj.get("minWitness") or {}).get("reproduciblePayloadOverrides")
            w_max_ov = (w_obj.get("maxWitness") or {}).get("reproduciblePayloadOverrides")
            if w_min_ov is not None or w_max_ov is not None:
                r_db_w["witness_reproducible_overrides_json"] = json.dumps(
                    {"minWitness": w_min_ov, "maxWitness": w_max_ov},
                    ensure_ascii=False,
                    sort_keys=True,
                )
            else:
                r_db_w["witness_reproducible_overrides_json"] = json.dumps(w_obj, ensure_ascii=False, sort_keys=True)
        else:
            r_db_w["witness_reproducible_overrides_json"] = ""

    change_columns = [
        "Gene_Symbol",
        "dataA_tpm",
        "dataB_tpm",
        "direction",
        "fold_change",
        "log2_fold_change",
        "calibrated_log2_fold_change",
        "calibrated_candidate_1_5x",
        "calibrated_ago2_eviction_log2fc",
        "baseline_repression_headroom_log2fc",
        "baseline_repression_headroom_raw_log2fc",
        "calibrated_repression_headroom_log2fc",
        "antagonistic_direct_vs_eviction_cancellation",
        "fractional_derepression_eta",
        "competition_hijack_z_score",
        "calibrated_perturbed_mirna_log2fc",
        "calibrated_sibling_family_log2fc",
        "calibrated_other_mirnas_log2fc",
        "calibrated_nonlinear_interaction_log2fc",
        "calibrated_tf_cascade_log2fc",
        "compositional_tpm_log2fc",
        "mechanism_class",
        "zero_effect_reason",
        "gene_role",
        "baseline_saturation_pct",
        "repression_headroom_fold",
        "primary_ago2_log2fc",
        "perturbed_mirna_log2fc",
        "endogenous_displacement_log2fc",
        "sibling_family_log2fc",
        "other_mirnas_log2fc",
        "nonlinear_interaction_log2fc",
        "attribution_reconstruction_error_log2fc",
        "proportional_allocation_other_log2fc",
        "tf_cascade_log2fc",
        "delta_bound_ago2_perturbed",
        "delta_bound_ago2_sibling",
        "delta_bound_ago2_other",
        "delta_rep_perturbed_mirna",
        "delta_rep_sibling_family",
        "delta_rep_other_mirnas",
        "isoform_min_log2fc",
        "isoform_max_log2fc",
        "isoform_outer_min_log2fc",
        "isoform_outer_max_log2fc",
        "isoform_achieved_min_log2fc",
        "isoform_achieved_max_log2fc",
        "isoform_sign_status",
        "isoform_direction_robust",
        "isoform_candidate_1_5x_status",
        "isoform_threshold_1_5x_robust",
        "isoform_candidate_inclusion_robust",
        "isoform_bound_guarantee",
        "isoform_bound_scope",
        "primary_isoform_min_log2fc",
        "primary_isoform_max_log2fc",
        "primary_isoform_outer_min_log2fc",
        "primary_isoform_outer_max_log2fc",
        "primary_isoform_achieved_min_log2fc",
        "primary_isoform_achieved_max_log2fc",
        "primary_isoform_sign_status",
        "primary_isoform_candidate_1_5x_status",
        "utr_only_min_log2fc",
        "utr_only_max_log2fc",
        "utr_only_sign_status",
        "utr_only_direction_robust",
        "utr_only_candidate_1_5x_status",
        "utr_only_threshold_1_5x_robust",
        "utr_only_bound_guarantee",
        "utr_only_enclosure_certified",
        "affinity_min_log2fc",
        "affinity_max_log2fc",
        "dose_sign_consistent",
        "dose_top20_stable",
        "dose_top20_all_grid",
        "dose_top20_down_stable_5_to_50",
        "dose_top20_up_stable_5_to_50",
        "representative_transcript_id",
        "target_site_types",
        "correction_R",
        "matched_molecules_dataA",
        "matched_molecules_dataB",
        "virtual_count",
        "witness_reproducible_overrides_json",
        "effective_model_config_hash",
    ]
    # Compute calibrated amplitude (`S-01`), 4-quadrant TargetScan discordance summary (`D-01`),
    # and Wet-Lab Prospective Protocol Card (`D-04`), plus in-memory single-gene lookup (`E-05`).
    req_in_mem_gene = _ec.normalize_gene_symbol(str(payload.get("_inMemoryTargetGene") or ""))
    skip_disk_csv_pert = bool(payload.get("_skipDiskCsv"))
    discordance_quadrants = {
        "indirectDerepressionNonTarget1_5x": [],
        "endogenousSaturationMaskedDirect": [],
        "concordantDirectRepression1_5x": [],
        "apaShorteningVulnerableDirect": [],
    }
    q1_pts: list[dict[str, Any]] = []
    q2_pts: list[dict[str, Any]] = []
    q3_pts: list[dict[str, Any]] = []
    q4_pts: list[dict[str, Any]] = []
    calibrated_up_1_5x_cnt = 0
    calibrated_down_1_5x_cnt = 0

    _sf_a_cal = survival_factor_a or {}
    _thr_15_cal = math.log2(1.5) - 1e-9
    _is_uncal_s2 = amplitude_calibration_mode_s2 in RAW_AMPLITUDE_MODES
    _static_sign_mult = 1.0 if direction == "up" else (-1.0 if direction == "down" else 0.0)
    for r_cal in data_b_rows:
        g_cal = str(r_cal.get("Gene_Symbol") or "")
        _raw_obj = r_cal.get("log2_fold_change")
        raw_lfc_v = float(_raw_obj) if isinstance(_raw_obj, (int, float)) and math.isfinite(float(_raw_obj)) else 0.0
        is_dir_cal = g_cal in direct_target_genes
        _pert_obj = r_cal.get("perturbed_mirna_log2fc")
        pert_ch_v = float(_pert_obj) if isinstance(_pert_obj, (int, float)) else None
        _disp_obj = r_cal.get("endogenous_displacement_log2fc")
        disp_ch_v = float(_disp_obj) if isinstance(_disp_obj, (int, float)) else None
        tf_ch_v = float(r_cal.get("tf_cascade_log2fc") or 0.0)
        s_a_true = float(_sf_a_cal.get(g_cal, 0.0))
        corr_fb = max(1.0, float(r_cal.get("correction_R") or r_cal.get("repression_headroom_fold") or 1.0))
        if (
            not is_dir_cal
            and raw_lfc_v == 0.0
            and (pert_ch_v is None or pert_ch_v == 0.0)
            and (disp_ch_v is None or disp_ch_v == 0.0)
            and tf_ch_v == 0.0
            and not r_cal.get("sibling_family_log2fc")
            and not r_cal.get("other_mirnas_log2fc")
            and not r_cal.get("nonlinear_interaction_log2fc")
        ):
            eff_sa0 = s_a_true if (0.0 < s_a_true <= 1.0) else (1.0 / corr_fb)
            raw_headroom_lfc_v = -math.log2(max(1e-6, min(1.0, eff_sa0)))
            if _is_uncal_s2:
                cal_headroom_lfc_v = raw_headroom_lfc_v
            elif amplitude_calibration_mode_s2 == "rate_space_kinetic_calibrated":
                _sm0 = (
                    max(0.78, min(1.28, math.pow(float(eff_stoich_for_cal_s2) / 0.048, 0.25)))
                    if eff_stoich_for_cal_s2 is not None and eff_stoich_for_cal_s2 > 0.0
                    else 1.0
                )
                cal_headroom_lfc_v = math.log2(
                    1.0 + (cal_indirect_gain_s2 * _sm0) * (math.pow(2.0, min(15.0, raw_headroom_lfc_v)) - 1.0)
                )
            else:
                cal_headroom_lfc_v = cal_indirect_gain_s2 * raw_headroom_lfc_v
            headroom_lfc_v = cal_headroom_lfc_v
            cal_lfc_v = 0.0
            r_cal["calibrated_log2_fold_change"] = 0.0
            r_cal["calibrated_perturbed_mirna_log2fc"] = 0.0
            r_cal["calibrated_sibling_family_log2fc"] = 0.0
            r_cal["calibrated_other_mirnas_log2fc"] = 0.0
            r_cal["calibrated_nonlinear_interaction_log2fc"] = 0.0
            r_cal["calibrated_tf_cascade_log2fc"] = 0.0
            eviction_amp_v = 0.0
            is_tug_of_war_cancel = False
        else:
            cal_lfc_v, headroom_lfc_v, cal_chs = _ec.calibrate_gene_channels(
                raw_lfc_v,
                is_direct_target=is_dir_cal,
                baseline_occupancy=float(r_cal.get("baseline_saturation_pct") or 0.0) / 100.0,
                baseline_survival_a=s_a_true,
                correction_r_fallback=corr_fb,
                calibration_mode=amplitude_calibration_mode_s2,
                perturbed_mirna_log2fc=pert_ch_v,
                endogenous_displacement_log2fc=disp_ch_v,
                sibling_family_log2fc=float(r_cal.get("sibling_family_log2fc") or 0.0),
                other_mirnas_log2fc=float(r_cal.get("other_mirnas_log2fc") or 0.0),
                nonlinear_interaction_log2fc=float(r_cal.get("nonlinear_interaction_log2fc") or 0.0),
                tf_cascade_log2fc=tf_ch_v,
                direct_gain=cal_direct_gain_s2,
                indirect_gain=cal_indirect_gain_s2,
                effective_stoichiometry_ratio=eff_stoich_for_cal_s2,
            )
            r_cal["calibrated_log2_fold_change"] = round(cal_lfc_v, 8)
            raw_headroom_lfc_v = float(cal_chs.pop("baseline_repression_headroom_raw_log2fc", headroom_lfc_v))
            cal_headroom_lfc_v = float(cal_chs.pop("calibrated_repression_headroom_log2fc", headroom_lfc_v))
            for ch_k, ch_v in cal_chs.items():
                r_cal[ch_k] = round(ch_v, 8)
            eviction_linear_v = (
                float(cal_chs["calibrated_sibling_family_log2fc"])
                + float(cal_chs["calibrated_other_mirnas_log2fc"])
            )
            comp_derep_v = eviction_linear_v + (float(cal_chs["calibrated_nonlinear_interaction_log2fc"]) if not is_dir_cal else 0.0)
            eviction_amp_v = eviction_linear_v if is_dir_cal else comp_derep_v
            dir_cal_ch_v = float(cal_chs["calibrated_perturbed_mirna_log2fc"])
            is_tug_of_war_cancel = bool(
                is_dir_cal
                and float(r_cal.get("dataA_tpm") or 0.0) > 0.0
                and ((dir_cal_ch_v <= -0.08 and eviction_amp_v >= 0.10) or (dir_cal_ch_v >= 0.08 and eviction_amp_v <= -0.10))
            )
        if _is_uncal_s2:
            raw_headroom_lfc_v = headroom_lfc_v
            cal_headroom_lfc_v = headroom_lfc_v
        r_cal["calibrated_ago2_eviction_log2fc"] = round(eviction_amp_v, 8)
        r_cal["baseline_repression_headroom_raw_log2fc"] = round(raw_headroom_lfc_v, 6)
        r_cal["calibrated_repression_headroom_log2fc"] = round(cal_headroom_lfc_v, 6)
        r_cal["baseline_repression_headroom_log2fc"] = round(cal_headroom_lfc_v, 6)
        r_cal["antagonistic_direct_vs_eviction_cancellation"] = is_tug_of_war_cancel
        eff_eta_gain = (cal_headroom_lfc_v / raw_headroom_lfc_v) if raw_headroom_lfc_v > 1e-12 else (1.0 if _is_uncal_s2 else CALIBRATED_INDIRECT_GAIN)
        eta_hij_v = (
            _ec.compute_fractional_derepression_eta(
                competition_derepression_log2fc=eviction_amp_v,
                baseline_repression_headroom_log2fc=cal_headroom_lfc_v,
                regularization_knee_log2fc=0.15 * max(1e-6, eff_eta_gain),
            )
            if (eviction_amp_v > 0.0 and float(r_cal.get("dataA_tpm") or 0.0) > 0.0)
            else 0.0
        )
        r_cal["fractional_derepression_eta"] = round(eta_hij_v, 6)
        r_cal["_comp_derep_pos_tmp"] = max(0.0, eviction_amp_v)
        is_cal_15 = bool(abs(cal_lfc_v) >= _thr_15_cal)
        r_cal["calibrated_candidate_1_5x"] = is_cal_15
        if is_cal_15 and float(r_cal.get("dataA_tpm") or 0.0) > 0.0:
            if cal_lfc_v > 0.0:
                calibrated_up_1_5x_cnt += 1
            else:
                calibrated_down_1_5x_cnt += 1
        r_cal.setdefault("apa_unmeasured_min_log2fc", round(raw_lfc_v, 6))
        r_cal.setdefault("apa_unmeasured_max_log2fc", round(raw_lfc_v, 6))
        r_cal["apa_assumption_dependent_1_5x"] = None if assay_hours_s2 else bool(
            bool(r_cal.get("apa_assumption_dependent_1_5x"))
            or str(r_cal.get("isoform_candidate_1_5x_status") or "") == "apa_assumption_dependent_1_5x"
        )
        cmeta_g = candidate_meta_by_gene.get(g_cal)
        static_wcs_g = float(cmeta_g.get("weighted_context_score") or 0.0) if cmeta_g is not None else 0.0
        r_cal["static_weighted_context_score"] = round(static_wcs_g, 4)
        static_ts_pred_lfc = _static_sign_mult * static_wcs_g if is_dir_cal else 0.0
        mirage_eff_lfc = cal_lfc_v if not _is_uncal_s2 else raw_lfc_v
        delta_vs_ts = mirage_eff_lfc - static_ts_pred_lfc
        nonlin_ch_g = float(r_cal["calibrated_nonlinear_interaction_log2fc"])
        sib_ch_g = float(r_cal["calibrated_sibling_family_log2fc"])
        iso_sign_st = str(r_cal.get("isoform_sign_status") or "")
        sat_pct_for_cls = float(r_cal.get("baseline_saturation_pct") or 0.0)
        if iso_sign_st == "sign_flip_confirmed":
            phenom_cls = "phenomenon_4_apa_isoform_flip"
        elif (not is_dir_cal and mirage_eff_lfc > 0 and eviction_amp_v > 0
              and (mirage_eff_lfc >= 0.15 or raw_lfc_v >= 0.10)):
            phenom_cls = "phenomenon_1_ago2_hijack_derepression"
        elif is_dir_cal and bool(r_cal.get("apa_assumption_dependent_1_5x")):
            phenom_cls = "phenomenon_4_apa_isoform_flip"
        elif is_dir_cal and abs(static_ts_pred_lfc) >= 0.22 and (sat_pct_for_cls >= 28.0 or abs(sib_ch_g) >= 0.03) and abs(mirage_eff_lfc) < 0.62 * abs(static_ts_pred_lfc):
            phenom_cls = "phenomenon_3_saturation_paralog_buffering"
        elif abs(nonlin_ch_g) >= 0.035 or (is_dir_cal and abs(delta_vs_ts) >= 0.22 and abs(mirage_eff_lfc) > abs(static_ts_pred_lfc)):
            phenom_cls = "phenomenon_2_boltzmann_cooperative_steric"
        else:
            phenom_cls = "concordant_or_neutral"
        r_cal["static_targetscan_pred_log2fc"] = round(static_ts_pred_lfc, 4)
        r_cal["mirage_vs_targetscan_delta_log2fc"] = round(delta_vs_ts, 4)
        r_cal["nonlinear_phenomenon_class"] = phenom_cls
        if float(r_cal.get("dataA_tpm") or 0.0) >= 1.0:
            sat_pct_g = float(r_cal.get("baseline_saturation_pct") or 0.0)
            pt_q = {
                "g": g_cal,
                "wcs": round(static_wcs_g, 4),
                "staticWcs": round(static_wcs_g, 4),
                "staticPredLog2FC": round(static_ts_pred_lfc, 4),
                "deltaVsStaticLog2FC": round(delta_vs_ts, 4),
                "phenomenonClass": phenom_cls,
                "y": round(mirage_eff_lfc, 4),
                "rawLog2FC": round(raw_lfc_v, 4),
                "yCal": round(cal_lfc_v, 4),
                "calibratedLog2FC": round(cal_lfc_v, 4),
                "sat": round(sat_pct_g, 2),
                "dir": bool(is_dir_cal),
                "m": str(r_cal.get("mechanism_class") or ""),
                "mech": str(r_cal.get("mechanism_class") or ""),
            }
            if (not is_dir_cal and cal_lfc_v > 0 and eviction_amp_v > 0
            and (cal_lfc_v >= math.log2(1.5) - 1e-9 or raw_lfc_v >= 0.15)):
                if cal_lfc_v >= math.log2(1.5) - 1e-9 and len(discordance_quadrants["indirectDerepressionNonTarget1_5x"]) < 25:
                    discordance_quadrants["indirectDerepressionNonTarget1_5x"].append(
                        {"Gene_Symbol": g_cal, "rawLog2FC": round(raw_lfc_v, 4), "calibratedLog2FC": round(cal_lfc_v, 4), "mechanism": r_cal.get("mechanism_class")}
                    )
                if len(q2_pts) < 35:
                    q2_pts.append({**pt_q, "q": "Q2"})
            elif is_dir_cal and static_wcs_g <= -0.15 and abs(raw_lfc_v) < 0.20:
                if sat_pct_g >= 35.0 and len(discordance_quadrants["endogenousSaturationMaskedDirect"]) < 25:
                    discordance_quadrants["endogenousSaturationMaskedDirect"].append(
                        {"Gene_Symbol": g_cal, "rawLog2FC": round(raw_lfc_v, 4), "staticWcs": round(static_wcs_g, 4), "baselineSaturationPct": sat_pct_g}
                    )
                if len(q1_pts) < 35:
                    q1_pts.append({**pt_q, "q": "Q1"})
            elif is_dir_cal and (cal_lfc_v <= -math.log2(1.5) + 1e-9 or raw_lfc_v <= -0.20):
                if cal_lfc_v <= -math.log2(1.5) + 1e-9 and len(discordance_quadrants["concordantDirectRepression1_5x"]) < 25:
                    discordance_quadrants["concordantDirectRepression1_5x"].append(
                        {"Gene_Symbol": g_cal, "rawLog2FC": round(raw_lfc_v, 4), "calibratedLog2FC": round(cal_lfc_v, 4), "staticWcs": round(static_wcs_g, 4)}
                    )
                if len(q3_pts) < 35:
                    q3_pts.append({**pt_q, "q": "Q3"})
            elif len(q4_pts) < 30 and abs(raw_lfc_v) < 0.20 and static_wcs_g > -0.15:
                q4_pts.append({**pt_q, "q": "Q4"})
            if bool(r_cal.get("apa_assumption_dependent_1_5x")) and len(discordance_quadrants["apaShorteningVulnerableDirect"]) < 25:
                discordance_quadrants["apaShorteningVulnerableDirect"].append(
                    {"Gene_Symbol": g_cal, "rawLog2FC": round(raw_lfc_v, 4), "apaMinLog2FC": r_cal.get("apa_unmeasured_min_log2fc"), "apaMaxLog2FC": r_cal.get("apa_unmeasured_max_log2fc")}
                )
    discordance_plot_points = q1_pts + q2_pts + q3_pts + q4_pts

    # R-08: Standardize within-perturbation non-target post-transcriptional competition hijack Z-score (`Z_hijack`)
    _nontarg_comp_vals = [
        float(r_z.get("_comp_derep_pos_tmp", 0.0))
        for r_z in data_b_rows
        if float(r_z.get("dataA_tpm") or 0.0) > 0.0
        and str(r_z.get("Gene_Symbol") or "") not in direct_target_genes
        and str(r_z.get("mechanism_class") or "") != "secondary_tf_cascade"
    ]
    _mu_comp = (math.fsum(_nontarg_comp_vals) / len(_nontarg_comp_vals)) if _nontarg_comp_vals else 0.0
    _var_comp = (
        math.fsum((v_c - _mu_comp) ** 2 for v_c in _nontarg_comp_vals) / max(1, len(_nontarg_comp_vals))
        if len(_nontarg_comp_vals) >= 2
        else 0.0
    )
    _sd_comp = math.sqrt(max(0.0, _var_comp))
    for r_z in data_b_rows:
        cp_v = float(r_z.pop("_comp_derep_pos_tmp", 0.0))
        if float(r_z.get("dataA_tpm") or 0.0) > 0.0 and _sd_comp > 1e-7:
            r_z["competition_hijack_z_score"] = round((cp_v - _mu_comp) / _sd_comp, 4)
        else:
            r_z["competition_hijack_z_score"] = 0.0
    _TOP_CHANGE_SYNC_KEYS = (
        "calibrated_log2_fold_change",
        "calibrated_candidate_1_5x",
        "calibrated_ago2_eviction_log2fc",
        "baseline_repression_headroom_log2fc",
        "baseline_repression_headroom_raw_log2fc",
        "calibrated_repression_headroom_log2fc",
        "antagonistic_direct_vs_eviction_cancellation",
        "fractional_derepression_eta",
        "competition_hijack_z_score",
        "calibrated_perturbed_mirna_log2fc",
        "calibrated_sibling_family_log2fc",
        "calibrated_other_mirnas_log2fc",
        "calibrated_nonlinear_interaction_log2fc",
        "calibrated_tf_cascade_log2fc",
        "static_weighted_context_score",
        "static_targetscan_pred_log2fc",
        "mirage_vs_targetscan_delta_log2fc",
        "nonlinear_phenomenon_class",
    )
    for _c_row in changed_1_5x_rows:
        _src_r = data_b_by_gene_map.get(str(_c_row.get("Gene_Symbol") or ""))
        if _src_r is not None:
            for _sync_k in _TOP_CHANGE_SYNC_KEYS:
                _c_row[_sync_k] = _src_r.get(_sync_k)
    for _c2_row in changed_2_0x_rows:
        _src_r2 = data_b_by_gene_map.get(str(_c2_row.get("Gene_Symbol") or ""))
        if _src_r2 is not None:
            for _sync_k in _TOP_CHANGE_SYNC_KEYS:
                _c2_row[_sync_k] = _src_r2.get(_sync_k)

    # Build TargetScan 8.0 vs MiRAGE Closed-System Split-View Summary (`4大非線形現象` direct comparison)
    phenom_counts: Counter[str] = Counter()
    split_cand_pool: list[dict[str, Any]] = []
    max_abs_delta_vs_ts = 0.0
    for r_sp in data_b_rows:
        if float(r_sp.get("dataA_tpm") or 0.0) < 1.0:
            continue
        p_cls = str(r_sp.get("nonlinear_phenomenon_class") or "concordant_or_neutral")
        phenom_counts[p_cls] += 1
        d_ts = float(r_sp.get("mirage_vs_targetscan_delta_log2fc") or 0.0)
        if abs(d_ts) > max_abs_delta_vs_ts:
            max_abs_delta_vs_ts = abs(d_ts)
        m_lfc = float(
            r_sp.get("calibrated_log2_fold_change")
            if amplitude_calibration_mode_s2 not in RAW_AMPLITUDE_MODES
            else r_sp.get("log2_fold_change") or 0.0
        )
        st_lfc = float(r_sp.get("static_targetscan_pred_log2fc") or 0.0)
        if p_cls != "concordant_or_neutral" or abs(m_lfc) >= 0.25 or abs(st_lfc) >= 0.25:
            split_cand_pool.append(
                {
                    "Gene_Symbol": str(r_sp["Gene_Symbol"]),
                    "isDirectTarget": str(r_sp["Gene_Symbol"]) in direct_target_genes,
                    "baselineTpm": round(float(r_sp.get("dataA_tpm") or 0.0), 2),
                    "staticTargetScanLog2FC": round(st_lfc, 4),
                    "staticWcs": round(float(r_sp.get("static_weighted_context_score") or 0.0), 4),
                    "mirageLog2FC": round(m_lfc, 4),
                    "mirageRawLog2FC": round(float(r_sp.get("log2_fold_change") or 0.0), 4),
                    "deltaNonlinearLog2FC": round(d_ts, 4),
                    "phenomenonClass": p_cls,
                    "mechanismClass": str(r_sp.get("mechanism_class") or ""),
                    "directChannelLog2FC": round(float(r_sp.get("calibrated_perturbed_mirna_log2fc", r_sp.get("perturbed_mirna_log2fc")) or 0.0), 4),
                    "ago2EvictionChannelLog2FC": round(float(r_sp.get("calibrated_other_mirnas_log2fc", r_sp.get("other_mirnas_log2fc")) or 0.0), 4),
                    "siblingParalogChannelLog2FC": round(float(r_sp.get("calibrated_sibling_family_log2fc", r_sp.get("sibling_family_log2fc")) or 0.0), 4),
                    "nonlinearCooperativeChannelLog2FC": round(float(r_sp.get("calibrated_nonlinear_interaction_log2fc", r_sp.get("nonlinear_interaction_log2fc")) or 0.0), 4),
                    "isoformMinLog2FC": round(float(r_sp.get("isoform_min_log2fc", r_sp.get("log2_fold_change")) or 0.0), 4),
                    "isoformMaxLog2FC": round(float(r_sp.get("isoform_max_log2fc", r_sp.get("log2_fold_change")) or 0.0), 4),
                    "isoformDirectionRobust": r_sp.get("isoform_direction_robust"),
                    "isoformSignStatus": str(r_sp.get("isoform_sign_status") or ""),
                    "baselineSaturationPct": round(float(r_sp.get("baseline_saturation_pct") or 0.0), 1),
                }
            )
    split_cand_pool.sort(
        key=lambda x: (
            0 if x["phenomenonClass"] != "concordant_or_neutral" else 1,
            -abs(float(x["deltaNonlinearLog2FC"])),
            -abs(float(x["mirageLog2FC"])),
            x["Gene_Symbol"],
        )
    )
    targetscan_split_comparison_summary = {
        "staticBaselineMethod": "TargetScanHuman 8.0 Weighted Context++ Score (Open-System Single-UTR Static Proxy)",
        "mirageEngineMethod": f"MiRAGE {_ec.MODEL_VERSION} Closed-System AGO2 Chemical-Potential & 1D Boltzmann Transfer-Matrix",
        "maxAbsNonlinearDeltaLog2FC": round(max_abs_delta_vs_ts, 4),
        "phenomenonCounts": {
            "phenomenon_1_ago2_hijack_derepression": int(phenom_counts.get("phenomenon_1_ago2_hijack_derepression", 0)),
            "phenomenon_2_boltzmann_cooperative_steric": int(phenom_counts.get("phenomenon_2_boltzmann_cooperative_steric", 0)),
            "phenomenon_3_saturation_paralog_buffering": int(phenom_counts.get("phenomenon_3_saturation_paralog_buffering", 0)),
            "phenomenon_4_apa_isoform_flip": int(phenom_counts.get("phenomenon_4_apa_isoform_flip", 0)),
            "concordant_or_neutral": int(phenom_counts.get("concordant_or_neutral", 0)),
        },
        "rows": split_cand_pool[:48],
    }

    zero_site_blind_spot_summary = _ec.compute_zero_site_blind_spot_summary(
        data_b_rows,
        direct_target_genes,
    )
    sponge_titration_sensor_summary = _ec.compute_guide_titration_and_discordant_sensors(
        per_guide_eq_a,
        data_b_rows,
        direct_target_genes,
        tissue_code=str(state.get("tissue") or ""),
    )

    in_mem_target_row: dict[str, Any] | None = data_b_by_gene_map.get(req_in_mem_gene) if req_in_mem_gene else None
    rep_card_gene = (
        req_in_mem_gene
        or (changed_1_5x_rows[0]["Gene_Symbol"] if changed_1_5x_rows else (sorted(direct_target_genes)[0] if direct_target_genes else (data_b_rows[0]["Gene_Symbol"] if data_b_rows else "TARGET")))
    )
    rep_card_utr_seq: str | None = None
    for _se_u in (state.get("utrSequenceEntries") or []):
        if isinstance(_se_u, dict) and str(_se_u.get("geneSymbol") or "").upper() == str(rep_card_gene).upper():
            rep_card_utr_seq = str(_se_u.get("sequence") or "") or None
            if rep_card_utr_seq:
                break
    if not rep_card_utr_seq and utr_isoform_profiles and str(rep_card_gene) in utr_isoform_profiles:
        for _ie_u in utr_isoform_profiles[str(rep_card_gene)]:
            if isinstance(_ie_u, dict) and _ie_u.get("sequence"):
                rep_card_utr_seq = str(_ie_u["sequence"])
                break
    wetlab_protocol_card = _ec.build_wetlab_protocol_card(
        perturbed_mirna=canonical,
        target_gene=str(rep_card_gene),
        perturbation_row=data_b_by_gene_map.get(str(rep_card_gene)),
        mirna_weights=base_weights,
        sibling_family_members=family_members,
        guide_sequence=perturbed_guide_seq_card,
        site_records=card_site_records if str(rep_card_gene) == str(card_cand_gene) else None,
        endogenous_human_seeds=endo_human_seeds_card,
        flanking_utr_sequence=rep_card_utr_seq,
    )
    _rip_ref_genes_s2 = set(getattr(sidecar_atlas_s2, "hela_rip_log2_enrichment", {}) or {})
    biophysical_stage_audit = _ec.evaluate_two_stage_biophysical_audit(
        gene_occupancy_rows=[
            {
                "Gene_Symbol": str(r_b["Gene_Symbol"]),
                "dataA_tpm": float(r_b.get("dataA_tpm") or 0.0),
                "baseline_bound_ago2_per_mrna": float((bound_ago2_data_a or {}).get(str(r_b["Gene_Symbol"]), 0.0)),
                "utr_length_nt": sidecar_atlas_s2.gene_utr_length_nt.get(str(r_b["Gene_Symbol"]).upper(), 1280),
                "local_au_fraction": sidecar_atlas_s2.gene_utr_au_fraction.get(str(r_b["Gene_Symbol"]).upper()),
            }
            for idx_b, r_b in enumerate(data_b_rows)
            if float(r_b.get("dataA_tpm") or 0.0) > 0.0
            and (idx_b < 500 or str(r_b["Gene_Symbol"]).upper() in _rip_ref_genes_s2)
        ]
    )

    write_data_b_csv = _ec.parse_bool_flag(payload.get("writeDataBCsv"), default=True)
    if not skip_disk_csv_pert:
        _ec.write_csv(results_root / job_id / file_1_5x, change_columns, changed_1_5x_rows)
        _ec.write_csv(results_root / job_id / file_2_0x, change_columns, changed_2_0x_rows)
    if not skip_disk_csv_pert and write_data_b_csv:
        _ec.write_csv(
            results_root / job_id / file_data_b,
            [
                "Gene_Symbol",
                "dataA_tpm",
                "dataB_tpm",
                "direction",
                "fold_change",
                "log2_fold_change",
                "calibrated_log2_fold_change",
                "calibrated_candidate_1_5x",
                "calibrated_ago2_eviction_log2fc",
                "baseline_repression_headroom_log2fc",
                "baseline_repression_headroom_raw_log2fc",
                "calibrated_repression_headroom_log2fc",
                "antagonistic_direct_vs_eviction_cancellation",
                "fractional_derepression_eta",
                "competition_hijack_z_score",
                "calibrated_perturbed_mirna_log2fc",
                "calibrated_sibling_family_log2fc",
                "calibrated_other_mirnas_log2fc",
                "calibrated_nonlinear_interaction_log2fc",
                "calibrated_tf_cascade_log2fc",
            "compositional_tpm_log2fc",
            "compositional_closure_gamma",
            "mechanism_class",
            "zero_effect_reason",
            "response_layer",
            "prediction_funnel_stage",
            "gene_role",
            "baseline_saturation_pct",
            "repression_headroom_fold",
            "primary_ago2_log2fc",
            "perturbed_mirna_log2fc",
            "endogenous_displacement_log2fc",
            "sibling_family_log2fc",
            "other_mirnas_log2fc",
            "nonlinear_interaction_log2fc",
            "attribution_reconstruction_error_log2fc",
            "proportional_allocation_other_log2fc",
            "tf_cascade_log2fc",
            "delta_bound_ago2_perturbed",
            "delta_bound_ago2_sibling",
            "delta_bound_ago2_other",
            "delta_rep_perturbed_mirna",
            "delta_rep_sibling_family",
            "delta_rep_other_mirnas",
            "isoform_min_log2fc",
            "isoform_max_log2fc",
            "isoform_outer_min_log2fc",
            "isoform_outer_max_log2fc",
            "isoform_achieved_min_log2fc",
            "isoform_achieved_max_log2fc",
            "isoform_sign_status",
            "isoform_direction_robust",
            "isoform_candidate_1_5x_status",
            "isoform_threshold_1_5x_robust",
            "isoform_candidate_inclusion_robust",
            "isoform_bound_guarantee",
            "isoform_bound_scope",
            "apa_unmeasured_min_log2fc",
            "apa_unmeasured_max_log2fc",
            "apa_assumption_dependent_1_5x",
            "primary_isoform_min_log2fc",
            "primary_isoform_max_log2fc",
            "primary_isoform_outer_min_log2fc",
            "primary_isoform_outer_max_log2fc",
            "primary_isoform_achieved_min_log2fc",
            "primary_isoform_achieved_max_log2fc",
            "primary_isoform_sign_status",
            "primary_isoform_candidate_1_5x_status",
            "utr_only_min_log2fc",
            "utr_only_max_log2fc",
            "utr_only_sign_status",
            "utr_only_direction_robust",
            "utr_only_candidate_1_5x_status",
            "utr_only_threshold_1_5x_robust",
            "utr_only_bound_guarantee",
            "utr_only_enclosure_certified",
            "affinity_min_log2fc",
            "affinity_max_log2fc",
            "dose_min_log2fc",
            "dose_max_log2fc",
            "dose_sign_consistent",
            "dose_sign_flip_interval",
            "dose_top20_stable",
            "dose_top20_all_grid",
            "dose_top20_down_stable_5_to_50",
            "dose_top20_up_stable_5_to_50",
            "locus_share_min_log2fc",
            "locus_share_max_log2fc",
            "locus_direction_robust",
            "locus_interior_sign_flip",
            "locus_evaluated_grid_range",
            "locus_evaluated_grid_shares",
            "locus_evaluated_grid_points",
            "bound_ago2_dataA",
            "bound_ago2_dataB",
            "representative_transcript_id",
            "target_site_types",
            "static_weighted_context_score",
            "static_targetscan_pred_log2fc",
            "mirage_vs_targetscan_delta_log2fc",
            "nonlinear_phenomenon_class",
            "correction_R",
            "matched_state_tpm_dataB",
            "matched_molecules_dataA",
            "matched_molecules_dataB",
            "virtual_count",
            "witness_reproducible_overrides_json",
            "effective_model_config_hash",
        ],
        data_b_rows,
    )

    all_warnings = extra_warnings + list(simulation["warnings"])
    files = {
        "changed1_5x": f"/api/results/{job_id}/{file_1_5x}",
        "changed2x": f"/api/results/{job_id}/{file_2_0x}",
        "dataB": (f"/api/results/{job_id}/{file_data_b}" if write_data_b_csv else None),
        "provenance": f"/api/results/{job_id}/{prov_filename}",
    }

    plot_y_axis_limit = 2.0
    _use_cal_plot_y = amplitude_calibration_mode_s2 not in RAW_AMPLITUDE_MODES
    _plot_y_col = "calibrated_log2_fold_change" if _use_cal_plot_y else "log2_fold_change"
    expressed_all_rows = [r for r in data_b_rows if float(r.get("dataA_tpm", 0.0)) > 0.0]
    hist_bin_edges = [-2.0 + 0.25 * k for k in range(17)]  # 16 bins spanning [-2.0, +2.0]
    hist_counts = [0] * 16
    hist_direct_counts = [0] * 16
    overflow_up_all = 0
    overflow_dn_all = 0
    mech_counts_all: Counter[str] = Counter()
    expressed_lfc_vals: list[float] = []
    for r_all in expressed_all_rows:
        mech_counts_all[str(r_all.get("mechanism_class", "unchanged"))] += 1
        raw_y = r_all.get(_plot_y_col, r_all.get("log2_fold_change", 0.0))
        yv = float(raw_y) if isinstance(raw_y, (int, float)) and math.isfinite(float(raw_y)) else 0.0
        expressed_lfc_vals.append(yv)
        if yv > plot_y_axis_limit:
            overflow_up_all += 1
        elif yv < -plot_y_axis_limit:
            overflow_dn_all += 1
        else:
            b_idx = min(15, max(0, int((yv + 2.0) / 0.25)))
            hist_counts[b_idx] += 1
            if str(r_all.get("Gene_Symbol") or "") in direct_target_genes:
                hist_direct_counts[b_idx] += 1
    median_expressed_lfc = round(_ec._median_float(expressed_lfc_vals), 4) if expressed_lfc_vals else 0.0

    def _row_eff_y(row_d: dict[str, Any]) -> float:
        rv = row_d.get(_plot_y_col, row_d.get("log2_fold_change", 0.0))
        return float(rv) if isinstance(rv, (int, float)) and math.isfinite(float(rv)) else 0.0

    shifted_rows = [
        r
        for r in data_b_rows
        if (r["direction"] != "unchanged" or (_use_cal_plot_y and bool(r.get("calibrated_candidate_1_5x"))))
        and isinstance(r["log2_fold_change"], (int, float))
        and math.isfinite(float(r["log2_fold_change"]))
        and float(r["dataA_tpm"]) > 0
    ]
    shifted_rows.sort(key=lambda r: (-abs(_row_eff_y(r)), -float(r["dataA_tpm"])))
    bg_rows = [
        r
        for r in data_b_rows
        if r["direction"] == "unchanged"
        and not (_use_cal_plot_y and bool(r.get("calibrated_candidate_1_5x")))
        and float(r["dataA_tpm"]) >= 1.0
    ]
    bg_step = max(1, len(bg_rows) // 60)
    sampled_bg = bg_rows[::bg_step][:60]
    shown_shifted = shifted_rows[:160]
    plot_points = []
    shown_overflow_cnt = 0
    for r in (shown_shifted + sampled_bg):
        yv = _row_eff_y(r)
        raw_yv = float(r["log2_fold_change"]) if isinstance(r["log2_fold_change"], (int, float)) else 0.0
        cal_yv = float(r.get("calibrated_log2_fold_change", raw_yv) or 0.0)
        ov_dir: str | None = None
        if yv > plot_y_axis_limit:
            ov_dir = "up"
            shown_overflow_cnt += 1
        elif yv < -plot_y_axis_limit:
            ov_dir = "down"
            shown_overflow_cnt += 1
        plot_points.append(
            {
                "g": str(r["Gene_Symbol"]),
                "x": round(math.log10(max(0.1, float(r["dataA_tpm"]))), 3),
                "y": round(yv, 4),
                "yRaw": round(raw_yv, 4),
                "yCal": round(cal_yv, 4),
                "m": str(r["mechanism_class"]),
                "r": str(r["gene_role"]),
                "ov": ov_dir,
            }
        )
    plot_summary = {
        "totalExpressedGenes": len(expressed_all_rows),
        "totalShiftedGenes": len(shifted_rows),
        "totalUnchangedGenes": len(expressed_all_rows) - len(shifted_rows),
        "displayedShiftedCount": len(shown_shifted),
        "displayedBackgroundSampleCount": len(sampled_bg),
        "displayedOutOfBoundsCount": shown_overflow_cnt,
        "yAxisLimit": plot_y_axis_limit,
        "axisClipAbsLog2FC": plot_y_axis_limit,
        "medianLog2FC": median_expressed_lfc,
        "allGenesOverflowUpCount": overflow_up_all,
        "allGenesOverflowDownCount": overflow_dn_all,
        "log2fcHistogramBinEdges": hist_bin_edges,
        "log2fcHistogramCounts": hist_counts,
        "histogramBins": [
            {
                "binMin": round(hist_bin_edges[k], 4),
                "binMax": round(hist_bin_edges[k + 1], 4),
                "lo": round(hist_bin_edges[k], 4),
                "hi": round(hist_bin_edges[k + 1], 4),
                "count": int(hist_counts[k]),
                "totalCount": int(hist_counts[k]),
                "directTargetCount": int(hist_direct_counts[k]),
            }
            for k in range(16)
        ],
        "mechanismCountsAllGenes": dict(mech_counts_all),
    }

    return_in_mem_rows = bool(payload.get("returnInMemoryRows") or payload.get("_returnInMemoryRows"))
    has_custom_utr_seqs = bool(state.get("utrSequenceIsoforms") or payload.get("utrSequences") or payload.get("utrSequencesText"))
    has_sample_rna_bg = bool(state.get("baselineRnaSource") == "user_provided" or state.get("hasCustomBaselineRna"))
    scope_flags: list[str] = []
    if assay_hours_s2 is not None:
        scope_flags.append("finite_time_scenario_envelopes_not_sharp_extrema")
    is_chronic_or_ko_regime = bool(
        tf_cascade_mode == "chronic"
        or preset_code in {"down_ko", "crispr_ko", "cluster_ko", "antagomir_kd", "lna_antagomir", "tough_decoy"}
    )
    if is_chronic_or_ko_regime:
        scope_flags.append("chronic_or_knockout_regime_secondary_compensatory_rewiring_possible")
    if not has_custom_utr_seqs:
        scope_flags.append("native_3prime_compensatory_noncanonical_sites_unscanned_without_utr_sequences")
    if not has_sample_rna_bg:
        scope_flags.append("reference_tissue_mrna_background_used_in_place_of_matched_baseline_rnaseq")
    applicability_scope_audit = {
        "validatedPrimaryRegime": "acute_exogenous_transfection_8_to_48h_with_matched_small_rna_and_mrna",
        "isWithinPrimaryValidatedRegime": not is_chronic_or_ko_regime,
        "regimeBanner": (
            "secondary_transcriptional_remodeling_dominant"
            if is_chronic_or_ko_regime
            else "primary_post_transcriptional_ago2_regime"
        ),
        "regimeBannerSeverity": "warning" if is_chronic_or_ko_regime else "info",
        "regimeWarningMessage": (
            "⚠ 慢性KO・長期阻害レジーム (Secondary Remodeling Dominant): 数日〜定常スケールの遺伝学的欠失・長期阻害では、"
            "一次AGO2占有変化に加えて2次転写因子・クロマチン再編が観測mRNA変動の主要成分となるため、"
            "探索的2次TF仮説層 (tfCascadeMode='chronic') と併せて解釈してください。"
            if is_chronic_or_ko_regime
            else None
        ),
        "native3PrimeCompensatoryScanningActive": has_custom_utr_seqs,
        "scopeLimitationFlags": scope_flags,
    }

    ret_pert_dict: dict[str, Any] = {
        "jobId": job_id,
        "optionRunId": option_run_id,
        "status": "completed",
        "option": "mirna_perturbation",
        "mirna": canonical,
        "effect": preset_code,
        "effectLabel": preset_label,
        "mode": preset_mode,
        "perturbationStage": perturbation_stage,
        "targetAccessibleFractions": target_accessible_fractions,
        "direction": direction,
        "multiplier": multiplier,
        "occupancy": occupancy,
        "assayDurationHours": assay_hours_s2,
        "applicabilityScopeAudit": applicability_scope_audit,
        "biophysicalStageValidationAudit": biophysical_stage_audit,
        "calibrationCoefficientProvenance": _ec.CALIBRATION_COEFFICIENT_PROVENANCE,
        "sidecarProvenanceSummary": sidecar_atlas_s2.summarize_provenance(),
        "specifiedPoolWeightShare": occupancy,
        "perturbFamily": perturb_family,
        "deletedPrecursorLoci": [loc["locusId"] for loc in deleted_loci_info],
        "locusShare": parsed_locus_share,
        "locusContributionDiagnostics": locus_diagnostics,
        "perArmRetention": per_arm_retention,
        "utrUsageMode": utr_usage_mode,
        "candidateTableEffectLayer": candidate_table_effect_layer,
        "isoformCooccurrenceSummary": isoform_cooccurrence_summary,
        "uncertainGeneRows": uncertain_gene_rows_out,
        "doseRangeStability": dose_range_stability,
        "counterfactualEquilibriumSummary": counterfactual_equilibrium_summary,
        "channelPhysicalDeltas": channel_physical_deltas,
        "perGuidePhysicalDeltas": per_guide_physical_deltas,
        "ago2PoolCoverageSummary": simulation.get("ago2_pool_coverage_summary") or state.get("ago2PoolCoverageSummary"),
        "predictionFunnel": prediction_funnel,
        "responseLayerSummary": response_layer_summary,
        "clusterId": cluster_id,
        "clusterLabel": cluster_label,
        "repressionMode": repression_mode,
        "ago2LoadingMode": ago2_loading_mode,
        "ago2PoolMode": ago2_pool_mode,
        "rankCouplingBeta": rank_coupling_beta,
        "tfCascadeMode": tf_cascade_mode,
        "tfCascadeEta": round(tf_cascade_eta, 4),
        "tfCascadeControl": tf_cascade_control,
        "tfCascadeDiagnostics": tf_diagnostics,
        "perturbationRealization": perturbation_realization,
        "postPerturbationLoadingMeasured": bool(post_loading_measured),
        "postPerturbationAgo2IpProvenance": post_ip_prov,
        "inferenceTimingMode": inference_timing_mode,
        "validationMaturityTier": val_tier_pert,
        "effectiveModelConfig": eff_cfg_step2,
        "effectiveModelConfigHash": eff_hash_step2,
        "executedEffectiveModelConfigHash": eff_hash_step2,
        "baselineRecomputedForModelOverride": bool(needs_recompute_a),
        "overriddenModelConfigFields": overridden_cfg_fields,
        "adoptedSiteKdProvenanceDataB": simulation.get("adopted_site_kd_provenance_by_gene"),
        "adoptedSiteDetailsDataB": simulation.get("adopted_site_details_by_gene"),
        "provenance": provenance_obj,
        "targetFamilies": families,
        "dbTargetCoverageStatus": db_target_coverage_status,
        "targetCoverageStatus": target_coverage_status,
        "dbPredictedTargetCount": db_pred_union_count,
        "sampleExpressedTargetCount": len(direct_target_genes),
        "perturbedMirnas": perturbed_members,
        "paralogDiagnostics": paralog_diagnostics,
        "validationRecommendations": validation_recommendations,
        "allPrioritizedGenes": [
            {"Gene_Symbol": g_pr, "log2_fold_change": data_b_by_gene_map[g_pr]["log2_fold_change"]}
            for idx_pr, g_pr in enumerate(
                _ec.prioritize_all_genes_without_alpha_truncation(
                    [str(r_pr["Gene_Symbol"]) for r_pr in data_b_rows if float(r_pr.get("dataA_tpm") or 0.0) > 0.0],
                    direct_target_genes=direct_target_genes,
                    tf_regulator_genes=set(HUMAN_TF_REGULATORS),
                    baseline_tpm=baseline_tpm,
                    effect_by_gene={str(r_pr["Gene_Symbol"]): abs(float(r_pr.get("log2_fold_change") or 0.0)) for r_pr in data_b_rows},
                )
            )
            if g_pr in data_b_by_gene_map
            and (
                idx_pr < 256
                or g_pr in direct_target_genes
                or g_pr in HUMAN_TF_REGULATORS
                or abs(float(data_b_by_gene_map[g_pr].get("log2_fold_change") or 0.0)) > 1e-5
            )
        ],
        "discordanceQuadrantsSummary": discordance_quadrants,
        "discordancePlotPoints": discordance_plot_points,
        "targetscanSplitComparisonSummary": targetscan_split_comparison_summary,
        "zeroSiteBlindSpotSummary": zero_site_blind_spot_summary,
        "spongeTitrationAndSensorSummary": sponge_titration_sensor_summary,
        "wetlabProtocolCard": wetlab_protocol_card,
        "_inMemoryTargetRow": in_mem_target_row,
        "plotPoints": plot_points,
        "plotSummary": plot_summary,
        "postPerturbationPoolShare": round(post_pool_share, 6),
        "realizedActiveAgo2Share": round(realized_active_ago2_share, 6),
        "realizedMatchedRiscShare": round(realized_matched_risc_share, 6),
        "matchingDiagnostics": simulation["matching_diagnostics"],
        "matchingDiagnosticsDataB": simulation["matching_diagnostics"],
        "file": files["changed1_5x"],
        "files": files,
        "summary": {
            "changed1_5x": len(changed_1_5x_rows),
            "changed2x": len(changed_2_0x_rows),
            "up1_5x": sum(1 for row in changed_1_5x_rows if row["direction"] == "up"),
            "down1_5x": sum(1 for row in changed_1_5x_rows if row["direction"] == "down"),
            "up2x": sum(1 for row in changed_2_0x_rows if row["direction"] == "up"),
            "down2x": sum(1 for row in changed_2_0x_rows if row["direction"] == "down"),
            "amplitudeCalibrationMode": amplitude_calibration_mode_s2,
            "calibratedChanged1_5x": calibrated_up_1_5x_cnt + calibrated_down_1_5x_cnt,
            "calibratedUpCount1_5x": calibrated_up_1_5x_cnt,
            "calibratedDownCount1_5x": calibrated_down_1_5x_cnt,
            "unchangedGenes": unchanged_count,
            "moleculeChangedGenes": mol_changed_count,
            "perturbedMirnaCount": len(perturbed_members),
            "targetCoverageStatus": target_coverage_status,
            "dbPredictedTargetCount": db_pred_union_count,
            "sampleExpressedTargetCount": len(direct_target_genes),
            "perturbationStatus": perturbation_status,
            "deltaActiveMolecules": delta_active_mols,
            "postPerturbationPoolShare": round(post_pool_share, 6),
            "realizedActiveAgo2Share": round(realized_active_ago2_share, 6),
            "realizedMatchedRiscShare": round(realized_matched_risc_share, 6),
            "compositionalClosureGamma": round(closure_gamma, 8),
            "compositionalClosureLog2Offset": round(closure_log2_offset, 8),
            "foldChangeNote": (
                "log2_fold_change is anchored to unperturbed transcripts (analogous to DESeq2/edgeR size-factor LFC); "
                "compositional_tpm_log2fc equals raw log2(dataB_tpm / dataA_tpm) = log2_fold_change + compositionalClosureLog2Offset."
            ),
            "tfCascadeStatus": tf_diagnostics["status"],
            "tfCascadeDriversActive": len(validation_recommendations["activeTfDrivers"]),
            "utrUsageMode": utr_usage_mode,
            "predictionFunnel": prediction_funnel,
            "responseLayerSummary": response_layer_summary,
            "dataBTpmTotal": round(math.fsum(data_b_map.values()), 6),
            "matchedPairs": simulation["summary"]["matchedPairs"],
            "correctedVirtualMrnaMolecules": simulation["summary"]["correctedVirtualMrnaMolecules"],
        },
        "warnings": all_warnings,
        "topChanges": changed_1_5x_rows[:25],
        "threeTabCandidateRows": {
            "directRepressionRows": sorted(
                [
                    r_t
                    for r_t in expressed_all_rows
                    if str(r_t.get("Gene_Symbol") or "") in direct_target_genes and _row_eff_y(r_t) <= -0.10
                ],
                key=lambda r_t: (_row_eff_y(r_t), -float(r_t.get("dataA_tpm", 0.0)), str(r_t.get("Gene_Symbol") or "")),
            )[:25],
            "zeroSiteHijackRows": sorted(
                [
                    r_t
                    for r_t in expressed_all_rows
                    if str(r_t.get("Gene_Symbol") or "") not in direct_target_genes
                    and str(r_t.get("mechanism_class") or "") != "secondary_tf_cascade"
                    and float(r_t.get("calibrated_ago2_eviction_log2fc") or 0.0) >= 0.05
                ],
                key=lambda r_t: (
                    -float(r_t.get("calibrated_ago2_eviction_log2fc") or 0.0),
                    -_row_eff_y(r_t),
                    str(r_t.get("Gene_Symbol") or ""),
                ),
            )[:25],
            "tugOfWarAndTrapRows": sorted(
                [
                    r_t
                    for r_t in expressed_all_rows
                    if bool(r_t.get("antagonistic_direct_vs_eviction_cancellation"))
                    or str(r_t.get("nonlinear_phenomenon_class") or "")
                    in {"phenomenon_3_saturation_paralog_buffering", "phenomenon_4_apa_isoform_flip"}
                ],
                key=lambda r_t: (
                    0 if bool(r_t.get("antagonistic_direct_vs_eviction_cancellation")) else 1,
                    -abs(float(r_t.get("mirage_vs_targetscan_delta_log2fc") or 0.0)),
                    str(r_t.get("Gene_Symbol") or ""),
                ),
            )[:25],
        },
    }
    if return_in_mem_rows:
        ret_pert_dict["inMemoryDataBRows"] = data_b_rows
        ret_pert_dict["inMemoryChanged1_5xRows"] = changed_1_5x_rows
        ret_pert_dict["inMemoryChanged2xRows"] = changed_2_0x_rows
    return ret_pert_dict
