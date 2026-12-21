"""Effective model configuration hashing, Step-1 baseline equilibrium (`run_analysis`), and Data-A state reconciliation."""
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
    '_compute_db_signature',
    '_merge_utr_isoform_profiles_preserving_sequences',
    'build_effective_model_config_and_hash',
    'build_option_provenance',
    'recompute_baseline_data_a_for_effective_config',
    'resolve_step2_effective_model_config',
    'resolve_step2_execution_context',
    'run_analysis',
]

def build_effective_model_config_and_hash(
    *,
    matching_mode: str,
    site_overlap_mode: str | None,
    continuous_survival_formula: str,
    coupled_kinetic_calibration_mode: str = DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    post_binding_efficacy_mode: str = DEFAULT_POST_BINDING_EFFICACY_MODE,
    masked_target_mirnas: set[str] | list[str] | None = None,
    masked_site_keys: set[tuple[str, str, int, int]] | None = None,
    close_site_interaction_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    steric_exclusion_gap_nt: int | None = None,
    unindexed_guide_background_sink: float | None = None,
    unindexed_guide_background_sink_mode: str = DEFAULT_BACKGROUND_SINK_MODE,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    site_affinity_overrides: dict[tuple[str, str, int, int], tuple[float, float | None]] | None = None,
    repression_strength: float = DEFAULT_REPRESSION_STRENGTH,
    repression_mode: str = "cooperative",
    rank_coupling_beta: float = 1.5,
    ago2_loading_mode: str = "calibrated",
    ago2_pool_mode: str = "proportional",
    active_mirna_fraction: float = DEFAULT_ACTIVE_MIRNA_FRACTION,
    cellular_occupancy_observed: bool = False,
    max_mirna_molecules: int = 12_000,
    max_mrna_molecules: int = 250_000,
    input_type: str = "ngs",
    profile_id: int = 0,
    random_seed: int = 0,
    cds_decoy_demand_fraction: float = 0.0,
    nonconserved_seed_sponge_fraction: float = 0.0,
    amplitude_calibration_mode: str = DEFAULT_AMPLITUDE_CALIBRATION_MODE,
    apo_ago2_turnover_ratio: float = DEFAULT_APO_AGO2_TURNOVER_RATIO,
    stoichiometry_mode: str = "fixed_canonical",
    local_accessibility_mode: str = "off",
    calibration_direct_gain: float = CALIBRATED_DEGRADATION_GAIN,
    calibration_indirect_gain: float = CALIBRATED_INDIRECT_GAIN,
    cds_sponge_overlap_mode: str = "non_overlapping_r07",
) -> tuple[dict[str, Any], str]:
    """Build canonical effective model configuration and SHA-256 signature for Data A / Data B parity (Item 1)."""
    phys = _ec.resolve_continuous_physics_config(
        matching_mode,
        site_overlap_mode=site_overlap_mode,
        continuous_survival_formula=continuous_survival_formula,
        close_site_interaction_mode=close_site_interaction_mode,
        steric_exclusion_gap_nt=steric_exclusion_gap_nt,
    )
    eff_ov = str(phys["site_overlap_mode"]) if matching_mode in _ec.CONTINUOUS_MATCHING_MODES else (site_overlap_mode or "not_applicable")
    eff_gap = int(phys["steric_exclusion_gap_nt"]) if matching_mode in _ec.CONTINUOUS_MATCHING_MODES else int(steric_exclusion_gap_nt or 0)
    canon_utr: dict[str, list[dict[str, Any]]] | None = None
    if utr_isoform_profiles:
        canon_utr = {}
        for gk in sorted(utr_isoform_profiles):
            canon_utr[str(gk)] = [
                {
                    "transcriptId": str(e.get("transcriptId") or ""),
                    "utrLengthNt": int(e.get("utrLengthNt") or e.get("utrLength") or 0),
                    "expressionShare": round(float(e.get("expressionShare") or 0.0), 10),
                    "isoformType": str(e.get("isoformType") or "tandem_apa").lower(),
                    "siteCoordinates": sorted(str(c) for c in e["siteCoordinates"]) if e.get("siteCoordinates") is not None else None,
                    "sequence": str(e.get("sequence") or ""),
                }
                for e in utr_isoform_profiles[gk]
            ]
    canon_site_ratios = (
        {
            str(gk): {str(ck): round(float(vv), 10) for ck, vv in sorted(utr_map.items())}
            for gk, utr_map in sorted(site_isoform_ratios.items())
        }
        if site_isoform_ratios
        else None
    )
    canon_gene_ratios = (
        {str(gk): round(float(vv), 10) for gk, vv in sorted(gene_isoform_ratios.items())}
        if gene_isoform_ratios
        else None
    )
    is_ago2_ip_obs = str(input_type).strip().lower() == "ago2_ip"
    eff_loading_cal = "linear" if is_ago2_ip_obs else str(ago2_loading_mode)
    eff_bgs_cfg = (
        DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY
        if unindexed_guide_background_sink is None
        else max(0.0, float(unindexed_guide_background_sink))
    )
    cfg = {
        "matchingMode": str(matching_mode),
        "siteOverlapMode": site_overlap_mode,
        "realizedSiteOverlapMode": eff_ov,
        "continuousSurvivalFormula": str(continuous_survival_formula),
        "coupledKineticCalibrationMode": str(coupled_kinetic_calibration_mode),
        "postBindingEfficacyMode": str(post_binding_efficacy_mode),
        "maskedTargetMirnas": sorted({str(m) for m in masked_target_mirnas if str(m)}) if masked_target_mirnas else [],
        "closeSiteInteractionMode": str(close_site_interaction_mode),
        "stericExclusionGapNt": eff_gap,
        "unindexedGuideBackgroundSinkCapacity": round(eff_bgs_cfg, 10),
        "unindexedGuideBackgroundSinkMode": str(unindexed_guide_background_sink_mode),
        "cdsDecoyDemandFraction": round(max(0.0, float(cds_decoy_demand_fraction)), 10),
        "amplitudeCalibrationMode": _ec.parse_amplitude_calibration_mode(amplitude_calibration_mode),
        "apoAgo2TurnoverRatio": round(max(1.0, float(apo_ago2_turnover_ratio)), 10),
        "geneIsoformRatios": canon_gene_ratios,
        "utrIsoformProfiles": canon_utr,
        "siteIsoformRatios": canon_site_ratios,
        "repressionStrength": round(float(repression_strength), 10),
        "repressionMode": str(repression_mode),
        "rankCouplingBeta": round(float(rank_coupling_beta), 10),
        "ago2LoadingMode": eff_loading_cal,
        "ago2ObservationStage": "post_loading_ago2_ip_measured" if is_ago2_ip_obs else "pre_loading_small_rna_supply",
        "ago2PoolMode": str(ago2_pool_mode),
        "activeMirnaFraction": round(float(active_mirna_fraction), 10),
        "cellularOccupancyObserved": bool(cellular_occupancy_observed),
        "maxMirnaMolecules": int(max_mirna_molecules),
        "maxMrnaMolecules": int(max_mrna_molecules),
        "inputType": str(input_type),
        "profileId": int(profile_id),
        "randomSeed": int(random_seed),
    }
    if masked_site_keys:
        cfg["maskedSiteKeys"] = _ec._serialize_masked_site_keys(masked_site_keys)
    if site_affinity_overrides:
        cfg["siteAffinityOverrides"] = _ec._serialize_site_affinity_overrides(site_affinity_overrides)
    cfg["nonconservedSeedSpongeFraction"] = round(max(0.0, float(nonconserved_seed_sponge_fraction)), 10)
    st_m_norm = str(stoichiometry_mode or "fixed_canonical").strip().lower()
    if st_m_norm in {"", "fixed", "canonical"}:
        st_m_norm = "fixed_canonical"
    cfg["stoichiometryMode"] = st_m_norm
    loc_m_norm = str(local_accessibility_mode or "off").strip().lower()
    if loc_m_norm in {"", "none", "uniform"}:
        loc_m_norm = "off"
    cfg["localAccessibilityMode"] = loc_m_norm
    eff_cal_dg = round(_ec.parse_calibration_gain(calibration_direct_gain, CALIBRATED_DEGRADATION_GAIN, "calibrationDirectGain"), 8)
    eff_cal_ig = round(_ec.parse_calibration_gain(calibration_indirect_gain, CALIBRATED_INDIRECT_GAIN, "calibrationIndirectGain"), 8)
    eff_cds_sp_ov = _ec.parse_cds_sponge_overlap_mode(cds_sponge_overlap_mode)
    if abs(eff_cal_dg - CALIBRATED_DEGRADATION_GAIN) > 1e-9:
        cfg["calibrationDirectGain"] = eff_cal_dg
    if abs(eff_cal_ig - CALIBRATED_INDIRECT_GAIN) > 1e-9:
        cfg["calibrationIndirectGain"] = eff_cal_ig
    if eff_cds_sp_ov != "non_overlapping_r07":
        cfg["cdsSpongeOverlapMode"] = eff_cds_sp_ov
    raw_json = json.dumps(cfg, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return cfg, f"sha256:{hashlib.sha256(raw_json.encode('utf-8')).hexdigest()}"


def _merge_utr_isoform_profiles_preserving_sequences(
    base_utr: dict[str, list[dict[str, Any]]] | None,
    pld_utr: dict[str, list[dict[str, Any]]] | None,
    *,
    saved_seq_entries: list[dict[str, Any]] | None = None,
    gene_isoform_ratios: dict[str, float] | None = None,
) -> dict[str, list[dict[str, Any]]] | None:
    """Merge Step-2 `utrIsoformProfiles` onto Step-1 `base_utr` without erasing sequence-backed MRE verification."""
    if not pld_utr:
        return base_utr
    if not base_utr:
        return pld_utr
    merged: dict[str, list[dict[str, Any]]] = {
        gn_b: [dict(e_b) for e_b in el_b] for gn_b, el_b in base_utr.items()
    }
    saved_entries_by_g: dict[str, list[dict[str, str]]] = {}
    if saved_seq_entries:
        for ent_s in saved_seq_entries:
            if isinstance(ent_s, dict) and ent_s.get("gene") and ent_s.get("sequence"):
                saved_entries_by_g.setdefault(str(ent_s["gene"]), []).append(
                    {
                        "gene": str(ent_s["gene"]),
                        "transcriptId": str(ent_s.get("transcriptId") or ""),
                        "sequence": str(ent_s["sequence"]),
                    }
                )
    for gn_p, p_list in pld_utr.items():
        b_list = base_utr.get(gn_p) or []
        seq_backed_b = [e_b for e_b in b_list if str(e_b.get("sequence") or "")]
        if not seq_backed_b or all(str(e_p.get("sequence") or "") for e_p in p_list):
            merged[gn_p] = [dict(e_p) for e_p in p_list]
            continue
        raw_g_seqs: list[dict[str, str]] = list(saved_entries_by_g.get(gn_p, ()))
        if not raw_g_seqs:
            for e_b in seq_backed_b:
                sq_b = str(e_b.get("sequence") or "")
                src_ids_b = [str(s) for s in (e_b.get("sourceTranscriptIds") or ()) if str(s).strip()]
                if src_ids_b:
                    for sid_b in src_ids_b:
                        raw_g_seqs.append({"gene": gn_p, "transcriptId": sid_b, "sequence": sq_b})
                else:
                    raw_g_seqs.append({"gene": gn_p, "transcriptId": str(e_b.get("transcriptId") or ""), "sequence": sq_b})
        verified_by_tx_or_sha: dict[str, dict[str, Any]] = {}
        for e_b in seq_backed_b:
            t_b = str(e_b.get("transcriptId") or "").strip()
            s_b = str(e_b.get("utrSequenceSha256") or "").strip().lower()
            if t_b:
                verified_by_tx_or_sha[t_b] = e_b
            if s_b:
                verified_by_tx_or_sha[s_b] = e_b
        _, reb_prof_g, _ = _ec.consolidate_gene_utr_sequence_isoforms(
            raw_g_seqs,
            utr_isoform_profiles={gn_p: [dict(e_p) for e_p in p_list]},
            gene_isoform_ratios=gene_isoform_ratios,
        )
        if reb_prof_g and gn_p in reb_prof_g:
            out_g_list: list[dict[str, Any]] = []
            for e_r in reb_prof_g[gn_p]:
                e_new = dict(e_r)
                ref_b = verified_by_tx_or_sha.get(str(e_new.get("transcriptId") or "").strip()) or verified_by_tx_or_sha.get(
                    str(e_new.get("utrSequenceSha256") or "").strip().lower()
                )
                if ref_b is not None:
                    for vk_r in (
                        "verifiedPhysicalDbSitesByOwner",
                        "verifiedDbSitesByOwner",
                        "verifiedDbSiteCoords",
                        "dbSitesSequenceVerified",
                    ):
                        if vk_r in ref_b and vk_r not in e_new:
                            e_new[vk_r] = ref_b[vk_r]
                out_g_list.append(e_new)
            merged[gn_p] = out_g_list
        else:
            merged[gn_p] = [dict(e_p) for e_p in p_list]
    return merged


def resolve_step2_effective_model_config(
    conn: sqlite3.Connection,
    state: dict[str, Any],
    payload: dict[str, Any] | None = None,
) -> tuple[dict[str, Any], str, dict[str, Any], str, bool, list[str]]:
    """Resolve Data A saved config vs Step 2 effective config, detecting any setting override requiring Data A recomputation."""
    raw_pld = payload or {}
    nested_opts = raw_pld.get("options")
    pld = {**(nested_opts if isinstance(nested_opts, dict) else {}), **raw_pld}
    base_mm = str(state["matchingMode"]).strip().lower()
    base_ov = str(state["siteOverlapMode"]) if state.get("siteOverlapMode") in _ec.VALID_SITE_OVERLAP_MODES else None
    base_sf = _ec.parse_continuous_survival_formula(state.get("continuousSurvivalFormula"))
    base_kc = _ec.parse_coupled_kinetic_calibration_mode(state.get("coupledKineticCalibrationMode"))
    base_pb = _ec.parse_post_binding_efficacy_mode(state.get("postBindingEfficacyMode"))
    base_mask = _ec.parse_masked_target_mirnas(conn, state.get("maskedTargetMirnas"))
    base_site_mask = _ec._parse_masked_site_keys(state.get("maskedSiteKeys"))
    base_cs = _ec.parse_close_site_interaction_mode(state.get("closeSiteInteractionMode"))
    base_gap = int(state["stericExclusionGapNt"]) if state.get("stericExclusionGapNt") not in (None, "") else None
    base_bgs = (
        max(0.0, float(state["unindexedGuideBackgroundSinkCapacity"]))
        if state.get("unindexedGuideBackgroundSinkCapacity") is not None
        else DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY
    )
    base_bgm = _ec.parse_background_sink_mode(state.get("unindexedGuideBackgroundSinkMode"))
    base_gir = state.get("geneIsoformRatios") if isinstance(state.get("geneIsoformRatios"), dict) else None
    base_utr = _ec.parse_utr_isoform_profiles(state.get("utrIsoformProfiles"))
    base_sir = _ec.parse_site_isoform_ratios(state.get("siteIsoformRatios"))
    base_sao = _ec.parse_site_affinity_overrides(state.get("siteAffinityOverrides"))
    base_rs = _ec.parse_repression_strength(state["repressionStrength"])
    base_rm = _ec.parse_repression_mode(state["repressionMode"])
    base_beta = _ec.parse_rank_coupling_beta(state["rankCouplingBeta"])
    base_lm = _ec.parse_ago2_loading_mode(state["ago2LoadingMode"])
    base_pm = _ec.parse_ago2_pool_mode(state["ago2PoolMode"])
    base_af = _ec.parse_fraction(state["activeMirnaFraction"], DEFAULT_ACTIVE_MIRNA_FRACTION)
    base_occ_obs = bool(state.get("baselineCellularOccupancyObserved", False))
    base_nmir = int(state["maxMirnaMolecules"])
    base_nmrna = int(state["maxMrnaMolecules"])
    base_it = str(state["inputType"])
    base_pid = int(state["profileId"])
    base_seed = int(state["randomSeed"])
    base_cds_decoy = _ec.parse_cds_decoy_demand_fraction(state.get("cdsDecoyDemandFraction"), 0.0)
    base_seed_sponge = _ec.parse_nonconserved_seed_sponge_fraction(state.get("nonconservedSeedSpongeFraction"), 0.0)
    base_amp_cal = _ec.parse_amplitude_calibration_mode(state.get("amplitudeCalibrationMode"))
    base_apo_turn = _ec.parse_apo_ago2_turnover_ratio(state.get("apoAgo2TurnoverRatio"), DEFAULT_APO_AGO2_TURNOVER_RATIO)
    saved_eff_cfg_obj = state.get("effectiveModelConfig") if isinstance(state.get("effectiveModelConfig"), dict) else {}
    base_stoich_mode = str(
        state.get("stoichiometryMode")
        or saved_eff_cfg_obj.get("stoichiometryMode")
        or "fixed_canonical"
    ).strip().lower()
    if base_stoich_mode in {"", "fixed", "canonical"}:
        base_stoich_mode = "fixed_canonical"
    base_loc_acc_mode = str(
        state.get("localAccessibilityMode")
        or saved_eff_cfg_obj.get("localAccessibilityMode")
        or "off"
    ).strip().lower()
    if base_loc_acc_mode in {"", "none", "uniform"}:
        base_loc_acc_mode = "off"
    base_cal_dg = _ec.parse_calibration_gain(
        state.get("calibrationDirectGain") or saved_eff_cfg_obj.get("calibrationDirectGain"),
        CALIBRATED_DEGRADATION_GAIN,
        "calibrationDirectGain",
    )
    base_cal_ig = _ec.parse_calibration_gain(
        state.get("calibrationIndirectGain") or saved_eff_cfg_obj.get("calibrationIndirectGain"),
        CALIBRATED_INDIRECT_GAIN,
        "calibrationIndirectGain",
    )
    base_cds_sp_ov = _ec.parse_cds_sponge_overlap_mode(
        state.get("cdsSpongeOverlapMode") or saved_eff_cfg_obj.get("cdsSpongeOverlapMode"),
        "non_overlapping_r07",
    )

    saved_cfg, computed_saved_hash = _ec.build_effective_model_config_and_hash(
        matching_mode=base_mm,
        site_overlap_mode=base_ov,
        continuous_survival_formula=base_sf,
        coupled_kinetic_calibration_mode=base_kc,
        post_binding_efficacy_mode=base_pb,
        masked_target_mirnas=base_mask,
        masked_site_keys=base_site_mask,
        close_site_interaction_mode=base_cs,
        steric_exclusion_gap_nt=base_gap,
        unindexed_guide_background_sink=base_bgs,
        unindexed_guide_background_sink_mode=base_bgm,
        gene_isoform_ratios=base_gir,
        utr_isoform_profiles=base_utr,
        site_isoform_ratios=base_sir,
        site_affinity_overrides=base_sao,
        repression_strength=base_rs,
        repression_mode=base_rm,
        rank_coupling_beta=base_beta,
        ago2_loading_mode=base_lm,
        ago2_pool_mode=base_pm,
        active_mirna_fraction=base_af,
        cellular_occupancy_observed=base_occ_obs,
        max_mirna_molecules=base_nmir,
        max_mrna_molecules=base_nmrna,
        input_type=base_it,
        profile_id=base_pid,
        random_seed=base_seed,
        cds_decoy_demand_fraction=base_cds_decoy,
        nonconserved_seed_sponge_fraction=base_seed_sponge,
        amplitude_calibration_mode=base_amp_cal,
        apo_ago2_turnover_ratio=base_apo_turn,
        stoichiometry_mode=base_stoich_mode,
        local_accessibility_mode=base_loc_acc_mode,
        calibration_direct_gain=base_cal_dg,
        calibration_indirect_gain=base_cal_ig,
        cds_sponge_overlap_mode=base_cds_sp_ov,
    )
    saved_hash = str(state.get("effectiveModelConfigHash") or computed_saved_hash)

    eff_mm = _ec.parse_matching_mode(pld["matchingMode"]) if pld.get("matchingMode") not in (None, "") else base_mm
    if "siteOverlapMode" in pld and pld.get("siteOverlapMode") not in (None, ""):
        raw_ov_p = str(pld["siteOverlapMode"]).strip().lower()
        if raw_ov_p not in _ec.VALID_SITE_OVERLAP_MODES:
            raise ValueError(f"siteOverlapMode must be one of {sorted(_ec.VALID_SITE_OVERLAP_MODES)}.")
        eff_ov: str | None = raw_ov_p
    else:
        eff_ov = base_ov
    eff_sf = (
        _ec.parse_continuous_survival_formula(pld["continuousSurvivalFormula"])
        if pld.get("continuousSurvivalFormula") not in (None, "")
        else base_sf
    )
    eff_kc = (
        _ec.parse_coupled_kinetic_calibration_mode(pld["coupledKineticCalibrationMode"])
        if pld.get("coupledKineticCalibrationMode") not in (None, "")
        else base_kc
    )
    eff_pb = (
        _ec.parse_post_binding_efficacy_mode(pld["postBindingEfficacyMode"])
        if pld.get("postBindingEfficacyMode") not in (None, "")
        else base_pb
    )
    eff_mask = (
        _ec.parse_masked_target_mirnas(conn, pld.get("maskedTargetMirnas"))
        if "maskedTargetMirnas" in pld and pld.get("maskedTargetMirnas") is not None
        else base_mask
    )
    eff_site_mask = (
        _ec._parse_masked_site_keys(pld.get("maskedSiteKeys"))
        if "maskedSiteKeys" in pld and pld.get("maskedSiteKeys") is not None
        else base_site_mask
    )
    eff_cs = (
        _ec.parse_close_site_interaction_mode(pld["closeSiteInteractionMode"])
        if pld.get("closeSiteInteractionMode") not in (None, "")
        else base_cs
    )
    eff_gap = int(pld["stericExclusionGapNt"]) if pld.get("stericExclusionGapNt") not in (None, "") else base_gap
    eff_bgs = (
        max(0.0, float(pld["unindexedGuideBackgroundSinkCapacity"]))
        if pld.get("unindexedGuideBackgroundSinkCapacity") not in (None, "")
        else base_bgs
    )
    eff_bgm = (
        _ec.parse_background_sink_mode(pld["unindexedGuideBackgroundSinkMode"])
        if pld.get("unindexedGuideBackgroundSinkMode") not in (None, "")
        else base_bgm
    )
    if "geneIsoformRatios" in pld and pld.get("geneIsoformRatios") is not None:
        pld_gir = _ec.parse_gene_isoform_ratios(pld["geneIsoformRatios"])
        eff_gir = ({**base_gir, **pld_gir} if (base_gir and pld_gir) else pld_gir)
    else:
        eff_gir = base_gir
    if "utrIsoformProfiles" in pld and pld.get("utrIsoformProfiles") is not None:
        has_seqs_cfg = bool(
            pld.get("utrSequences")
            or pld.get("utrSequencesText")
            or state.get("utrSequenceEntries")
            or (base_utr and any(str(e_b.get("sequence") or "") for el_b in base_utr.values() for e_b in el_b))
        )
        pld_utr = _ec.parse_utr_isoform_profiles(pld["utrIsoformProfiles"], allow_share_map_entries=has_seqs_cfg)
        eff_utr = _ec._merge_utr_isoform_profiles_preserving_sequences(
            base_utr,
            pld_utr,
            saved_seq_entries=state.get("utrSequenceEntries") if isinstance(state.get("utrSequenceEntries"), list) else None,
            gene_isoform_ratios=eff_gir,
        )
    else:
        eff_utr = base_utr
    if "siteIsoformRatios" in pld and pld.get("siteIsoformRatios") is not None:
        pld_sir = _ec.parse_site_isoform_ratios(pld["siteIsoformRatios"])
        eff_sir = ({**base_sir, **pld_sir} if (base_sir and pld_sir) else pld_sir)
    else:
        eff_sir = base_sir
    if "siteAffinityOverrides" in pld and pld.get("siteAffinityOverrides") is not None:
        pld_sao = _ec.parse_site_affinity_overrides(pld["siteAffinityOverrides"])
        eff_sao = ({**base_sao, **pld_sao} if (base_sao and pld_sao) else pld_sao)
    else:
        eff_sao = base_sao
    eff_rs = _ec.parse_repression_strength(pld["repressionStrength"]) if pld.get("repressionStrength") not in (None, "") else base_rs
    eff_rm = _ec.parse_repression_mode(pld["repressionMode"]) if pld.get("repressionMode") not in (None, "") else base_rm
    eff_beta = _ec.parse_rank_coupling_beta(pld["rankCouplingBeta"]) if pld.get("rankCouplingBeta") not in (None, "") else base_beta
    eff_lm = _ec.parse_ago2_loading_mode(pld["ago2LoadingMode"]) if pld.get("ago2LoadingMode") not in (None, "") else base_lm
    eff_pm = _ec.parse_ago2_pool_mode(pld["ago2PoolMode"]) if pld.get("ago2PoolMode") not in (None, "") else base_pm
    if pld.get("observedCellularAgo2OccupancyFraction") not in (None, ""):
        eff_af = float(pld["observedCellularAgo2OccupancyFraction"])
        if not math.isfinite(eff_af) or not (0.0 < eff_af <= 1.0):
            raise ValueError("observedCellularAgo2OccupancyFraction must be in (0.0, 1.0].")
        eff_occ_obs = True
    elif pld.get("activeMirnaFraction") not in (None, ""):
        eff_af = _ec.parse_fraction(pld["activeMirnaFraction"], base_af)
        # Never mark cellularOccupancyObserved=True unless observedCellularAgo2OccupancyFraction was explicitly assayed (`P1-06`)
        eff_occ_obs = bool(base_occ_obs)
    else:
        eff_af = base_af
        eff_occ_obs = base_occ_obs
    eff_nmrna = int(pld["maxMrnaMolecules"]) if pld.get("maxMrnaMolecules") not in (None, "") else base_nmrna
    if pld.get("stoichiometryRatio") not in (None, ""):
        sr_ov = _ec.parse_stoichiometry_ratio(pld["stoichiometryRatio"])
        eff_nmir = max(100, min(_ec.MAX_MIRNA_MOLECULES, int(round(eff_nmrna * float(sr_ov))))) if sr_ov is not None else base_nmir
    elif pld.get("maxMirnaMolecules") not in (None, ""):
        eff_nmir = int(pld["maxMirnaMolecules"])
    else:
        eff_nmir = base_nmir

    eff_seed = int(pld["randomSeed"]) if pld.get("randomSeed") not in (None, "") else base_seed
    eff_cds_decoy = (
        _ec.parse_cds_decoy_demand_fraction(pld["cdsDecoyDemandFraction"], base_cds_decoy)
        if pld.get("cdsDecoyDemandFraction") not in (None, "")
        else base_cds_decoy
    )
    eff_seed_sponge = (
        _ec.parse_nonconserved_seed_sponge_fraction(pld["nonconservedSeedSpongeFraction"], base_seed_sponge)
        if pld.get("nonconservedSeedSpongeFraction") not in (None, "")
        else base_seed_sponge
    )
    eff_amp_cal = (
        _ec.parse_amplitude_calibration_mode(pld["amplitudeCalibrationMode"])
        if pld.get("amplitudeCalibrationMode") not in (None, "")
        else base_amp_cal
    )
    eff_apo_turn = (
        _ec.parse_apo_ago2_turnover_ratio(pld["apoAgo2TurnoverRatio"], base_apo_turn)
        if pld.get("apoAgo2TurnoverRatio") not in (None, "")
        else base_apo_turn
    )
    eff_stoich_mode = (
        str(pld["stoichiometryMode"]).strip().lower()
        if pld.get("stoichiometryMode") not in (None, "")
        else base_stoich_mode
    )
    if eff_stoich_mode in {"", "fixed", "canonical"}:
        eff_stoich_mode = "fixed_canonical"
    eff_loc_acc_mode = (
        str(pld["localAccessibilityMode"]).strip().lower()
        if pld.get("localAccessibilityMode") not in (None, "")
        else base_loc_acc_mode
    )
    if eff_loc_acc_mode in {"", "none", "uniform"}:
        eff_loc_acc_mode = "off"
    eff_cal_dg = (
        _ec.parse_calibration_gain(pld["calibrationDirectGain"], base_cal_dg, "calibrationDirectGain")
        if pld.get("calibrationDirectGain") not in (None, "")
        else base_cal_dg
    )
    eff_cal_ig = (
        _ec.parse_calibration_gain(pld["calibrationIndirectGain"], base_cal_ig, "calibrationIndirectGain")
        if pld.get("calibrationIndirectGain") not in (None, "")
        else base_cal_ig
    )
    eff_cds_sp_ov = (
        _ec.parse_cds_sponge_overlap_mode(pld["cdsSpongeOverlapMode"], base_cds_sp_ov)
        if pld.get("cdsSpongeOverlapMode") not in (None, "")
        else base_cds_sp_ov
    )
    if (
        eff_stoich_mode != base_stoich_mode
        and pld.get("stoichiometryRatio") in (None, "")
        and pld.get("maxMirnaMolecules") in (None, "")
    ):
        base_rho_s2 = 0.048
        if eff_stoich_mode not in {"fixed_canonical", "off"}:
            btpm_s2 = state.get("baselineTpm") or state.get("dataA")
            cal_rho_s2, _ = _ec.resolve_effective_stoichiometry_ratio(
                base_rho_s2,
                stoichiometry_mode=eff_stoich_mode,
                tissue_code=str(state.get("tissue") or "") or None,
                baseline_tpm={str(k): float(v) for k, v in btpm_s2.items()} if isinstance(btpm_s2, dict) else None,
            )
            eff_nmir = max(100, min(_ec.MAX_MIRNA_MOLECULES, int(round(eff_nmrna * cal_rho_s2))))
        else:
            eff_nmir = max(100, min(_ec.MAX_MIRNA_MOLECULES, int(round(eff_nmrna * base_rho_s2))))

    eff_cfg, eff_hash = _ec.build_effective_model_config_and_hash(
        matching_mode=eff_mm,
        site_overlap_mode=eff_ov,
        continuous_survival_formula=eff_sf,
        coupled_kinetic_calibration_mode=eff_kc,
        post_binding_efficacy_mode=eff_pb,
        masked_target_mirnas=eff_mask,
        masked_site_keys=eff_site_mask,
        close_site_interaction_mode=eff_cs,
        steric_exclusion_gap_nt=eff_gap,
        unindexed_guide_background_sink=eff_bgs,
        unindexed_guide_background_sink_mode=eff_bgm,
        gene_isoform_ratios=eff_gir,
        utr_isoform_profiles=eff_utr,
        site_isoform_ratios=eff_sir,
        site_affinity_overrides=eff_sao,
        repression_strength=eff_rs,
        repression_mode=eff_rm,
        rank_coupling_beta=eff_beta,
        ago2_loading_mode=eff_lm,
        ago2_pool_mode=eff_pm,
        active_mirna_fraction=eff_af,
        cellular_occupancy_observed=eff_occ_obs,
        max_mirna_molecules=eff_nmir,
        max_mrna_molecules=eff_nmrna,
        input_type=base_it,
        profile_id=base_pid,
        random_seed=eff_seed,
        cds_decoy_demand_fraction=eff_cds_decoy,
        nonconserved_seed_sponge_fraction=eff_seed_sponge,
        amplitude_calibration_mode=eff_amp_cal,
        apo_ago2_turnover_ratio=eff_apo_turn,
        stoichiometry_mode=eff_stoich_mode,
        local_accessibility_mode=eff_loc_acc_mode,
        calibration_direct_gain=eff_cal_dg,
        calibration_indirect_gain=eff_cal_ig,
        cds_sponge_overlap_mode=eff_cds_sp_ov,
    )
    changed_fields = sorted(set(eff_cfg) | set(saved_cfg))
    changed_fields = [k for k in changed_fields if eff_cfg.get(k) != saved_cfg.get(k)]
    needs_recompute_a = bool(eff_hash != saved_hash or changed_fields)
    return eff_cfg, eff_hash, saved_cfg, saved_hash, needs_recompute_a, changed_fields


def resolve_step2_execution_context(
    conn: sqlite3.Connection,
    state: dict[str, Any],
    payload: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Single authoritative Step 1 + Step 2 effective configuration & per-gene isoform merger for ALL Step 2 endpoints (Stage 3)."""
    raw_pld = payload or {}
    nested_opts = raw_pld.get("options")
    pld = {**(nested_opts if isinstance(nested_opts, dict) else {}), **raw_pld}
    (
        eff_cfg,
        eff_hash,
        saved_cfg,
        saved_hash,
        needs_recompute_a,
        overridden_fields,
    ) = _ec.resolve_step2_effective_model_config(conn, state, pld)

    base_gir = state.get("geneIsoformRatios") if isinstance(state.get("geneIsoformRatios"), dict) else None
    if "geneIsoformRatios" in pld and pld.get("geneIsoformRatios") is not None:
        pld_gir = _ec.parse_gene_isoform_ratios(pld["geneIsoformRatios"])
        gene_isoform_ratios: dict[str, float] | None = ({**base_gir, **pld_gir} if (base_gir and pld_gir) else pld_gir)
    else:
        gene_isoform_ratios = base_gir

    base_utr = _ec.parse_utr_isoform_profiles(state.get("utrIsoformProfiles"))
    raw_s2_utr_seqs = pld.get("utrSequences") if pld.get("utrSequences") is not None else pld.get("utrSequencesText")
    has_s2_utr_seqs = bool(raw_s2_utr_seqs is not None and (not isinstance(raw_s2_utr_seqs, str) or raw_s2_utr_seqs.strip()))
    if "utrIsoformProfiles" in pld and pld.get("utrIsoformProfiles") is not None:
        has_seqs_ctx = bool(
            has_s2_utr_seqs
            or state.get("utrSequenceEntries")
            or (base_utr and any(str(e_b.get("sequence") or "") for el_b in base_utr.values() for e_b in el_b))
        )
        pld_utr = _ec.parse_utr_isoform_profiles(pld["utrIsoformProfiles"], allow_share_map_entries=has_seqs_ctx)
        utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = _ec._merge_utr_isoform_profiles_preserving_sequences(
            base_utr,
            pld_utr,
            saved_seq_entries=state.get("utrSequenceEntries") if isinstance(state.get("utrSequenceEntries"), list) else None,
            gene_isoform_ratios=gene_isoform_ratios,
        )
    else:
        utr_isoform_profiles = base_utr
    utr_isoform_profiles_with_step2_seqs = utr_isoform_profiles
    if has_s2_utr_seqs:
        parsed_s2_utr_seqs = _ec.parse_utr_sequences_payload(raw_s2_utr_seqs)
        if parsed_s2_utr_seqs:
            _, utr_isoform_profiles_with_step2_seqs, s2_utr_meta = _ec.consolidate_gene_utr_sequence_isoforms(
                parsed_s2_utr_seqs,
                utr_isoform_profiles=utr_isoform_profiles,
                gene_isoform_ratios=gene_isoform_ratios,
            )
            if utr_isoform_profiles_with_step2_seqs and s2_utr_meta:
                _ec._annotate_verified_db_sites_on_utr_profiles(
                    conn,
                    _ec._get_db_binding_site_bundle(conn),
                    utr_isoform_profiles_with_step2_seqs,
                    s2_utr_meta,
                )
            needs_recompute_a = True

    base_sir = _ec.parse_site_isoform_ratios(state.get("siteIsoformRatios"))
    if "siteIsoformRatios" in pld and pld.get("siteIsoformRatios") is not None:
        pld_sir = _ec.parse_site_isoform_ratios(pld["siteIsoformRatios"])
        site_isoform_ratios: dict[str, dict[str, float]] | None = (
            {**base_sir, **pld_sir} if (base_sir and pld_sir) else pld_sir
        )
    else:
        site_isoform_ratios = base_sir

    base_sao = _ec.parse_site_affinity_overrides(state.get("siteAffinityOverrides"))
    if "siteAffinityOverrides" in pld and pld.get("siteAffinityOverrides") is not None:
        pld_sao = _ec.parse_site_affinity_overrides(pld["siteAffinityOverrides"])
        site_affinity_overrides: dict[SiteAffinityOverrideKey, tuple[float, float | None]] | None = (
            {**base_sao, **pld_sao} if (base_sao and pld_sao) else pld_sao
        )
    else:
        site_affinity_overrides = base_sao
    _ec.validate_site_affinity_overrides_against_utr_profiles(
        site_affinity_overrides, utr_isoform_profiles_with_step2_seqs, context_label="resolve_step2_execution_context"
    )

    eff_mm = str(eff_cfg["matchingMode"])
    site_ov = str(eff_cfg["siteOverlapMode"]) if eff_cfg.get("siteOverlapMode") in _ec.VALID_SITE_OVERLAP_MODES else None
    surv_f = str(eff_cfg["continuousSurvivalFormula"])
    cal_m = str(eff_cfg["coupledKineticCalibrationMode"])
    cs_m = str(eff_cfg["closeSiteInteractionMode"])
    st_gap = int(eff_cfg["stericExclusionGapNt"]) if eff_cfg.get("stericExclusionGapNt") not in (None, "") else None
    phys_cfg = _ec.resolve_continuous_physics_config(
        eff_mm,
        site_overlap_mode=site_ov,
        continuous_survival_formula=surv_f,
        close_site_interaction_mode=cs_m,
        steric_exclusion_gap_nt=st_gap,
    )
    input_t = str(eff_cfg["inputType"])
    is_ago2_ip = input_t.strip().lower() == "ago2_ip"
    eff_lm = "linear" if is_ago2_ip else str(eff_cfg["ago2LoadingMode"])
    masked_set = set(eff_cfg["maskedTargetMirnas"]) if eff_cfg.get("maskedTargetMirnas") else None
    masked_site_keys = _ec._parse_masked_site_keys(eff_cfg.get("maskedSiteKeys"))
    seed_val = (
        int(pld["randomSeed"])
        if pld.get("randomSeed") not in (None, "")
        else int(eff_cfg["randomSeed"])
    )
    if (
        surv_f == "coupled_steady_state_kinetic"
        and cal_m == "baseline_calibrated"
        and not isinstance(state.get("baselineSubpopCalibrationDataA"), dict)
    ):
        needs_recompute_a = True

    return {
        "eff_cfg": eff_cfg,
        "eff_hash": eff_hash,
        "saved_cfg": saved_cfg,
        "saved_hash": saved_hash,
        "needs_recompute_a": needs_recompute_a,
        "overridden_fields": overridden_fields,
        "matching_mode": eff_mm,
        "max_mirna_molecules": int(eff_cfg["maxMirnaMolecules"]),
        "max_mrna_molecules": int(eff_cfg["maxMrnaMolecules"]),
        "repression_strength": float(eff_cfg["repressionStrength"]),
        "repression_mode": str(eff_cfg["repressionMode"]),
        "rank_coupling_beta": float(eff_cfg["rankCouplingBeta"]),
        "ago2_loading_mode": eff_lm,
        "is_ago2_ip_input": is_ago2_ip,
        "ago2_pool_mode": str(eff_cfg["ago2PoolMode"]),
        "active_mirna_fraction": float(eff_cfg["activeMirnaFraction"]),
        "cellular_occupancy_observed": bool(eff_cfg.get("cellularOccupancyObserved", False)),
        "site_overlap_mode": site_ov,
        "continuous_survival_formula": surv_f,
        "coupled_kinetic_calibration_mode": cal_m,
        "post_binding_efficacy_mode": str(eff_cfg["postBindingEfficacyMode"]),
        "masked_target_mirnas": masked_set,
        "masked_site_keys": masked_site_keys,
        "close_site_interaction_mode": cs_m,
        "steric_exclusion_gap_nt": st_gap,
        "phys_cfg": phys_cfg,
        "unindexed_guide_bg_sink": float(eff_cfg["unindexedGuideBackgroundSinkCapacity"]),
        "unindexed_guide_bg_sink_mode": str(eff_cfg["unindexedGuideBackgroundSinkMode"]),
        "cds_decoy_demand_fraction": float(eff_cfg.get("cdsDecoyDemandFraction", 0.0)),
        "nonconserved_seed_sponge_fraction": float(eff_cfg.get("nonconservedSeedSpongeFraction", 0.0)),
        "amplitude_calibration_mode": str(eff_cfg.get("amplitudeCalibrationMode", DEFAULT_AMPLITUDE_CALIBRATION_MODE)),
        "apo_ago2_turnover_ratio": float(eff_cfg.get("apoAgo2TurnoverRatio", DEFAULT_APO_AGO2_TURNOVER_RATIO)),
        "stoichiometry_mode": str(eff_cfg.get("stoichiometryMode", "fixed_canonical")),
        "local_accessibility_mode": str(eff_cfg.get("localAccessibilityMode", "off")),
        "calibration_direct_gain": float(eff_cfg.get("calibrationDirectGain", CALIBRATED_DEGRADATION_GAIN)),
        "calibration_indirect_gain": float(eff_cfg.get("calibrationIndirectGain", CALIBRATED_INDIRECT_GAIN)),
        "cds_sponge_overlap_mode": str(eff_cfg.get("cdsSpongeOverlapMode", "non_overlapping_r07")),
        "gene_isoform_ratios": gene_isoform_ratios,
        "utr_isoform_profiles": utr_isoform_profiles,
        "utr_isoform_profiles_with_step2_seqs": utr_isoform_profiles_with_step2_seqs,
        "site_isoform_ratios": site_isoform_ratios,
        "site_affinity_overrides": site_affinity_overrides,
        "input_type": input_t,
        "profile_id": int(eff_cfg["profileId"]),
        "seed": seed_val,
    }


def recompute_baseline_data_a_for_effective_config(
    conn: sqlite3.Connection,
    state: dict[str, Any],
    eff_cfg: dict[str, Any],
    *,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[Any, float]] | None = None,
    gene_isoform_ratios: dict[str, float] | None = None,
    masked_target_mirnas: set[str] | None = None,
    masked_site_keys: set[tuple[str, str, int, int]] | None = None,
    site_affinity_overrides: dict[tuple[str, str, int, int], tuple[float, float | None]] | None = None,
    include_coupled_snapshot: bool = False,
) -> dict[str, Any]:
    """Recompute Baseline Data A under `eff_cfg` so Step 1 and Step 2 share identical model physics (Reviewer Items 1 & 4)."""
    baseline_tpm = {str(k): float(v) for k, v in (state.get("baselineTpm") or state.get("dataA") or {}).items()}
    saved_base_weights = {str(k): float(v) for k, v in state["mirnaWeights"].items()}
    raw_base_weights = {str(k): float(v) for k, v in (state.get("rawMirnaWeights") or saved_base_weights).items()}
    is_ago2_ip = str(eff_cfg.get("inputType") or state.get("inputType") or "").strip().lower() == "ago2_ip"
    saved_lm = "linear" if is_ago2_ip else _ec.parse_ago2_loading_mode(state["ago2LoadingMode"])
    eff_lm = "linear" if is_ago2_ip else str(eff_cfg["ago2LoadingMode"])
    if is_ago2_ip:
        # Empirically measured post-loading AGO2-IP composition NEVER passes through supply-to-loading 5'-nt/w^0.72 calibration!
        eff_base_weights = dict(raw_base_weights)
        eff_base_w_sum = math.fsum(max(0.0, float(v)) for v in eff_base_weights.values())
    elif eff_lm != saved_lm and state.get("rawMirnaWeights"):
        eff_base_weights = _ec.calibrate_mirna_weights_for_ago2(conn, raw_base_weights, eff_lm)
        eff_base_w_sum = math.fsum(max(0.0, float(v)) for v in eff_base_weights.values())
    else:
        eff_base_weights = saved_base_weights
        eff_base_w_sum = (
            float(state["baseMirnaWeightSum"])
            if state.get("baseMirnaWeightSum") is not None
            else math.fsum(max(0.0, float(v)) for v in eff_base_weights.values())
        )
    eff_mask_set = (
        masked_target_mirnas
        if masked_target_mirnas is not None
        else (set(eff_cfg.get("maskedTargetMirnas") or ()) or None)
    )
    eff_site_mask_set = (
        masked_site_keys
        if masked_site_keys is not None
        else _ec._parse_masked_site_keys(eff_cfg.get("maskedSiteKeys"))
    )
    eff_occ_obs_re = bool(eff_cfg.get("cellularOccupancyObserved", state.get("baselineCellularOccupancyObserved", False)))
    pin_ago2_ip_re = bool(eff_occ_obs_re or state.get("ago2IpBaselinePinnedToActiveFraction", False))
    fix_loaded_a_re: dict[str, float] | None = None
    if pin_ago2_ip_re and str(eff_cfg["matchingMode"]) in _ec.CONTINUOUS_MATCHING_MODES and eff_base_w_sum > 0.0:
        rho_re = float(eff_cfg["maxMirnaMolecules"]) / max(1.0, float(eff_cfg["maxMrnaMolecules"]))
        occ_re = float(eff_cfg["activeMirnaFraction"])
        fix_loaded_a_re = {
            m_k: rho_re * occ_re * (max(0.0, float(v_k)) / eff_base_w_sum)
            for m_k, v_k in sorted(eff_base_weights.items())
            if float(v_k) > 0.0
        }
    sim_a_re = _ec.simulate_expression_profile(
        conn,
        profile_id=int(eff_cfg["profileId"]),
        input_type=str(eff_cfg["inputType"]),
        mirna_weights=eff_base_weights,
        matching_mode=str(eff_cfg["matchingMode"]),
        max_mirna_molecules=int(eff_cfg["maxMirnaMolecules"]),
        max_mrna_molecules=int(eff_cfg["maxMrnaMolecules"]),
        active_mirna_fraction=float(eff_cfg["activeMirnaFraction"]),
        observed_cellular_occupancy_measured=pin_ago2_ip_re,
        fixed_loaded_risc_by_mirna=fix_loaded_a_re,
        repression_strength=float(eff_cfg["repressionStrength"]),
        repression_mode=str(eff_cfg["repressionMode"]),
        rank_coupling_beta=float(eff_cfg["rankCouplingBeta"]),
        ago2_pool_mode=str(eff_cfg["ago2PoolMode"]),
        seed=int(eff_cfg["randomSeed"]),
        baseline_tpm=baseline_tpm,
        raw_mirna_weights=raw_base_weights,
        continuous_survival_formula=str(eff_cfg["continuousSurvivalFormula"]),
        coupled_kinetic_calibration_mode=str(eff_cfg["coupledKineticCalibrationMode"]),
        is_baseline_state=True,
        close_site_interaction_mode=str(eff_cfg["closeSiteInteractionMode"]),
        steric_exclusion_gap_nt=eff_cfg.get("stericExclusionGapNt"),
        unindexed_guide_background_sink=(
            float(eff_cfg["unindexedGuideBackgroundSinkCapacity"])
            if eff_cfg.get("unindexedGuideBackgroundSinkCapacity") is not None
            else DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY
        ),
        unindexed_guide_background_sink_mode=str(eff_cfg["unindexedGuideBackgroundSinkMode"]),
        gene_isoform_ratios=gene_isoform_ratios,
        utr_isoform_profiles=utr_isoform_profiles,
        site_isoform_ratios=site_isoform_ratios,
        base_mirna_weight_sum=eff_base_w_sum,
        site_overlap_mode=(
            str(eff_cfg["siteOverlapMode"]) if eff_cfg.get("siteOverlapMode") in _ec.VALID_SITE_OVERLAP_MODES else None
        ),
        post_binding_efficacy_mode=str(eff_cfg["postBindingEfficacyMode"]),
        masked_target_mirnas=eff_mask_set,
        masked_site_keys=eff_site_mask_set,
        physical_site_affinity_overrides=(
            site_affinity_overrides
            if site_affinity_overrides is not None
            else _ec.parse_site_affinity_overrides(eff_cfg.get("siteAffinityOverrides"))
        ),
        include_coupled_snapshot=include_coupled_snapshot,
        apo_ago2_turnover_ratio=float(eff_cfg.get("apoAgo2TurnoverRatio", DEFAULT_APO_AGO2_TURNOVER_RATIO)),
        cds_decoy_demand_fraction=float(eff_cfg.get("cdsDecoyDemandFraction", 0.0)),
        nonconserved_seed_sponge_fraction=float(eff_cfg.get("nonconservedSeedSpongeFraction", 0.0)),
        tissue_code=str(state.get("tissue") or "") or None,
        local_accessibility_mode=str(eff_cfg.get("localAccessibilityMode") or "off"),
        cds_sponge_overlap_mode=str(eff_cfg.get("cdsSpongeOverlapMode") or "non_overlapping_r07"),
    )
    _da_rows, corr_r_re, data_a_re, _ = _ec.compute_correction_and_data_a(sim_a_re["expression_rows"])
    return {
        "sim_a": sim_a_re,
        "base_weights": eff_base_weights,
        "base_mirna_weight_sum": eff_base_w_sum,
        "raw_base_weights": raw_base_weights,
        "correction_r": corr_r_re,
        "data_a": data_a_re,
        "matched_data_a": sim_a_re["matched_counts_by_gene"],
        "repression_data_a": sim_a_re["repression_sums_by_gene"],
        "repression_by_gene_mirna_a": sim_a_re["repression_by_gene_mirna"],
        "bound_ago2_data_a": sim_a_re["bound_ago2_by_gene"],
        "bound_ago2_by_mirna_a": sim_a_re["bound_ago2_by_gene_mirna"],
        "corrected_virtual_mrna_a": float(sim_a_re["summary"]["correctedVirtualMrnaMolecules"]),
        "counterfactual_sites_a": sim_a_re.get("counterfactual_gene_state"),
        "survival_bounds_a": sim_a_re.get("survival_bounds_by_gene") or {},
        "survival_factor_a": sim_a_re.get("survival_factor") or {},
        "per_guide_eq_a": sim_a_re.get("per_guide_equilibrium") or {},
        "baseline_subpop_cal_a": sim_a_re.get("baseline_subpop_calibration_by_gene"),
        "active_counts_by_mirna_a": sim_a_re["active_counts_by_mirna"],
        "coupled_snap_a": sim_a_re.get("_coupled_solver_snapshot"),
    }


def run_analysis(
    db_path: Path,
    payload: dict[str, Any],
    results_root: Path,
    *,
    transient_input_path: Path | None = None,
    transient_source_label: str | None = None,
    input_digest: str | None = None,
    transient_baseline_path: Path | None = None,
    transient_baseline_label: str | None = None,
) -> dict[str, Any]:
    tissue_code = str(payload.get("tissue") or "").strip()
    condition = str(payload.get("condition") or "").strip()
    input_type = str(payload.get("inputType") or "ngs").strip()
    file_text = str(payload.get("fileText") or payload.get("pastedText") or "")
    file_name = str(payload.get("fileName") or payload.get("serverFilePath") or "")
    demo_input = str(payload.get("demoInput") or "").strip()
    options = payload.get("options") or {}

    if demo_input == _ec.DEMO_HCT116_FASTQ:
        if os.environ.get("MIRAGE_ENABLE_HCT116_DEMO") != "1":
            raise ValueError(
                "The HCT116 SRA demo is disabled. Set MIRAGE_ENABLE_HCT116_DEMO=1 "
                "only after verifying its provenance and terms."
            )
        tissue_code = "colon"
        condition = "cancer"
        input_type = "ngs"
        file_name = demo_input

    if not demo_input and payload.get("dataUseAcknowledged") is not True:
        raise ValueError(
            "Confirm that you are authorized to analyze the input and that it contains no "
            "prohibited patient-identifiable, controlled-access, or confidential data."
        )

    if condition not in {"normal", "cancer"}:
        raise ValueError("Condition must be 'normal' or 'cancer'.")
    if input_type not in {"ngs", "microarray", "ago2_ip", "aqseq"}:
        raise ValueError("inputType must be 'ngs', 'microarray', 'ago2_ip', or 'aqseq'.")
    if not tissue_code:
        raise ValueError("Tissue is required.")

    raw_preset = str(options.get("presetProfile") or payload.get("presetProfile") or "").strip()
    if raw_preset == "paper_benchmark":
        raw_preset = _ec.DEFAULT_CANONICAL_PRESET_ID
    elif raw_preset == "legacy_discrete_stable_da":
        raw_preset = "discrete_stable_da"
    elif raw_preset == "paper_benchmark_v1_22_1":
        raw_preset = "paper_benchmark_v1_22_2"
    elif not raw_preset and options.get("matchingMode") in (None, "") and payload.get("matchingMode") in (None, ""):
        raw_preset = _ec.DEFAULT_CANONICAL_PRESET_ID
    if raw_preset and raw_preset != "custom" and raw_preset not in _ec.ANALYSIS_PRESET_PROFILES:
        raise ValueError(f"Unknown presetProfile {raw_preset!r}. Expected one of {sorted(_ec.ANALYSIS_PRESET_PROFILES)} or 'custom'.")
    if raw_preset in _ec.PAPER_SIDECAR_REQUIRED_PRESETS:
        _ec.get_biophysical_sidecar_atlas(require_npz=True)
    preset_defaults = _ec.ANALYSIS_PRESET_PROFILES.get(raw_preset, {})
    merged_opt: dict[str, Any] = {**preset_defaults, **options}

    max_mrna_molecules = int(merged_opt.get("maxMrnaMolecules") or DEFAULT_MAX_MRNA_MOLECULES)
    if max_mrna_molecules < 1000:
        raise ValueError("maxMrnaMolecules must be at least 1000.")
    if max_mrna_molecules > _ec.MAX_MRNA_MOLECULES:
        raise ValueError(f"maxMrnaMolecules must be <= {_ec.MAX_MRNA_MOLECULES}.")

    explicit_stoich_provided = (
        options.get("stoichiometryRatio") not in (None, "")
        or payload.get("stoichiometryRatio") not in (None, "")
    )
    explicit_max_mirna_provided = (
        options.get("maxMirnaMolecules") not in (None, "")
        or payload.get("maxMirnaMolecules") not in (None, "")
    )
    stoich_ratio_opt = (
        None
        if (explicit_max_mirna_provided and not explicit_stoich_provided)
        else _ec.parse_stoichiometry_ratio(merged_opt.get("stoichiometryRatio"))
    )
    if stoich_ratio_opt is not None:
        max_mirna_molecules = max(100, min(_ec.MAX_MIRNA_MOLECULES, int(round(max_mrna_molecules * stoich_ratio_opt))))
    else:
        max_mirna_molecules = int(merged_opt.get("maxMirnaMolecules") or DEFAULT_MAX_MIRNA_MOLECULES)
    if max_mirna_molecules < 100:
        raise ValueError("maxMirnaMolecules must be at least 100.")
    if max_mirna_molecules > _ec.MAX_MIRNA_MOLECULES:
        raise ValueError(f"maxMirnaMolecules must be <= {_ec.MAX_MIRNA_MOLECULES}.")
    effective_stoich_ratio = round(max_mirna_molecules / max_mrna_molecules, 8)

    default_active_frac = 1.0 if input_type == "ago2_ip" else DEFAULT_ACTIVE_MIRNA_FRACTION
    default_loading_mode = (
        "linear"
        if input_type == "ago2_ip"
        else ("5nt_linear" if input_type == "aqseq" else DEFAULT_AGO2_LOADING_MODE)
    )
    explicit_active_frac_provided = (
        options.get("activeMirnaFraction") not in (None, "")
        or payload.get("activeMirnaFraction") not in (None, "")
    )
    raw_obs_occ_opt = (
        payload.get("observedCellularAgo2OccupancyFraction")
        if payload.get("observedCellularAgo2OccupancyFraction") not in (None, "")
        else options.get("observedCellularAgo2OccupancyFraction")
    )
    if raw_obs_occ_opt not in (None, ""):
        active_mirna_fraction = float(raw_obs_occ_opt)
        if not math.isfinite(active_mirna_fraction) or not (0.0 < active_mirna_fraction <= 1.0):
            raise ValueError("observedCellularAgo2OccupancyFraction must be in (0.0, 1.0].")
    elif input_type == "ago2_ip" and not explicit_active_frac_provided:
        active_mirna_fraction = 1.0
    else:
        active_mirna_fraction = _ec.parse_fraction(merged_opt.get("activeMirnaFraction"), default_active_frac)
    repression_strength = _ec.parse_repression_strength(
        merged_opt.get("repressionStrength"),
        DEFAULT_REPRESSION_STRENGTH,
    )
    repression_mode = _ec.parse_repression_mode(merged_opt.get("repressionMode"), DEFAULT_REPRESSION_MODE)
    if input_type == "ago2_ip":
        # Post-loading AGO2-IP measures already-loaded RISC composition and NEVER applies supply-to-loading calibration!
        ago2_loading_mode = "linear"
    elif input_type == "aqseq":
        # AQ-seq (4N randomized adapter + spike-in absolute molar miRNA quantification) eliminates T4-ligase w^0.72 distortion
        # while retaining 5'-nt MID pocket affinity (`5nt_linear`), overriding preset `calibrated` unless caller explicitly set another mode.
        caller_explicit_aq_loading = (
            payload.get("ago2LoadingMode") not in (None, "")
            or (
                options.get("ago2LoadingMode") not in (None, "")
                and (not raw_preset or options.get("ago2LoadingMode") != preset_defaults.get("ago2LoadingMode") or bool(options.get("_explicitAgo2LoadingMode")))
            )
        )
        raw_aq_lm = payload.get("ago2LoadingMode") or options.get("ago2LoadingMode")
        ago2_loading_mode = _ec.parse_ago2_loading_mode(raw_aq_lm, "5nt_linear") if caller_explicit_aq_loading else "5nt_linear"
    else:
        ago2_loading_mode = _ec.parse_ago2_loading_mode(merged_opt.get("ago2LoadingMode"), default_loading_mode)
    ago2_pool_mode = _ec.parse_ago2_pool_mode(merged_opt.get("ago2PoolMode"), DEFAULT_AGO2_POOL_MODE)
    rank_coupling_beta = _ec.parse_rank_coupling_beta(
        merged_opt.get("rankCouplingBeta"),
        DEFAULT_RANK_COUPLING_BETA,
    )
    matching_mode = str(merged_opt.get("matchingMode") or payload.get("matchingMode") or "stable_da").strip()
    if matching_mode not in _ec.VALID_MATCHING_MODES:
        raise ValueError(
            "matchingMode must be 'stable_da', 'continuous_langmuir', 'loading_competition_only', "
            "'target_depletion_only', 'no_competition', or 'greedy'."
        )
    raw_overlap = merged_opt.get("siteOverlapMode") or payload.get("siteOverlapMode")
    site_overlap_mode: str | None = None
    if raw_overlap is not None and str(raw_overlap).strip():
        site_overlap_mode = str(raw_overlap).strip().lower()
        if site_overlap_mode not in _ec.VALID_SITE_OVERLAP_MODES:
            raise ValueError(
                "siteOverlapMode must be 'competitive', 'exact_coordinate_only', or 'independent'."
            )
    continuous_survival_formula = _ec.parse_continuous_survival_formula(
        merged_opt.get("continuousSurvivalFormula") or payload.get("continuousSurvivalFormula")
    )
    coupled_kinetic_calibration_mode = _ec.parse_coupled_kinetic_calibration_mode(
        merged_opt.get("coupledKineticCalibrationMode") or payload.get("coupledKineticCalibrationMode")
    )
    post_binding_efficacy_mode = _ec.parse_post_binding_efficacy_mode(
        merged_opt.get("postBindingEfficacyMode") or payload.get("postBindingEfficacyMode")
    )
    raw_masked_targets_opt = (
        merged_opt.get("maskedTargetMirnas")
        if merged_opt.get("maskedTargetMirnas") is not None
        else payload.get("maskedTargetMirnas")
    )
    raw_masked_sites_opt = (
        merged_opt.get("maskedSiteKeys")
        if merged_opt.get("maskedSiteKeys") is not None
        else payload.get("maskedSiteKeys")
    )
    masked_site_keys = _ec._parse_masked_site_keys(raw_masked_sites_opt)
    close_site_interaction_mode = _ec.parse_close_site_interaction_mode(
        merged_opt.get("closeSiteInteractionMode") or payload.get("closeSiteInteractionMode")
    )
    raw_steric_gap = (
        merged_opt.get("stericExclusionGapNt")
        if merged_opt.get("stericExclusionGapNt") not in (None, "")
        else payload.get("stericExclusionGapNt")
    )
    steric_exclusion_gap_nt: int | None = None
    if raw_steric_gap not in (None, ""):
        steric_exclusion_gap_nt = int(raw_steric_gap)
        if steric_exclusion_gap_nt < 0 or steric_exclusion_gap_nt > 200:
            raise ValueError("stericExclusionGapNt must be between 0 and 200.")
    raw_bg_sink = (
        merged_opt.get("unindexedGuideBackgroundSinkCapacity")
        if merged_opt.get("unindexedGuideBackgroundSinkCapacity") not in (None, "")
        else payload.get("unindexedGuideBackgroundSinkCapacity")
    )
    unindexed_guide_background_sink = DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY
    if raw_bg_sink not in (None, ""):
        unindexed_guide_background_sink = float(raw_bg_sink)
        if not math.isfinite(unindexed_guide_background_sink) or unindexed_guide_background_sink < 0.0:
            raise ValueError("unindexedGuideBackgroundSinkCapacity must be a finite number >= 0.")
    unindexed_guide_background_sink_mode = _ec.parse_background_sink_mode(
        merged_opt.get("unindexedGuideBackgroundSinkMode") or payload.get("unindexedGuideBackgroundSinkMode")
    )
    raw_cds_decoy = (
        merged_opt.get("cdsDecoyDemandFraction")
        if merged_opt.get("cdsDecoyDemandFraction") not in (None, "")
        else payload.get("cdsDecoyDemandFraction")
    )
    cds_decoy_demand_fraction = _ec.parse_cds_decoy_demand_fraction(raw_cds_decoy, 0.0)
    raw_seed_sponge = (
        merged_opt.get("nonconservedSeedSpongeFraction")
        if merged_opt.get("nonconservedSeedSpongeFraction") not in (None, "")
        else payload.get("nonconservedSeedSpongeFraction")
    )
    nonconserved_seed_sponge_fraction = _ec.parse_nonconserved_seed_sponge_fraction(raw_seed_sponge, 0.0)
    amplitude_calibration_mode = _ec.parse_amplitude_calibration_mode(
        merged_opt.get("amplitudeCalibrationMode") or payload.get("amplitudeCalibrationMode")
    )
    raw_apo_turn_s1 = (
        merged_opt.get("apoAgo2TurnoverRatio")
        if merged_opt.get("apoAgo2TurnoverRatio") not in (None, "")
        else payload.get("apoAgo2TurnoverRatio")
    )
    apo_ago2_turnover_ratio = _ec.parse_apo_ago2_turnover_ratio(raw_apo_turn_s1, DEFAULT_APO_AGO2_TURNOVER_RATIO)
    stoichiometry_mode = str(merged_opt.get("stoichiometryMode") or payload.get("stoichiometryMode") or "fixed_canonical").strip().lower()
    local_accessibility_mode = str(merged_opt.get("localAccessibilityMode") or payload.get("localAccessibilityMode") or "off").strip().lower()
    raw_cal_dg_s1 = (
        merged_opt.get("calibrationDirectGain")
        if merged_opt.get("calibrationDirectGain") not in (None, "")
        else payload.get("calibrationDirectGain")
    )
    calibration_direct_gain = _ec.parse_calibration_gain(raw_cal_dg_s1, CALIBRATED_DEGRADATION_GAIN, "calibrationDirectGain")
    raw_cal_ig_s1 = (
        merged_opt.get("calibrationIndirectGain")
        if merged_opt.get("calibrationIndirectGain") not in (None, "")
        else payload.get("calibrationIndirectGain")
    )
    calibration_indirect_gain = _ec.parse_calibration_gain(raw_cal_ig_s1, CALIBRATED_INDIRECT_GAIN, "calibrationIndirectGain")
    raw_cds_sp_ov_s1 = (
        merged_opt.get("cdsSpongeOverlapMode")
        if merged_opt.get("cdsSpongeOverlapMode") not in (None, "")
        else payload.get("cdsSpongeOverlapMode")
    )
    cds_sponge_overlap_mode = _ec.parse_cds_sponge_overlap_mode(raw_cds_sp_ov_s1, "non_overlapping_r07")
    if stoichiometry_mode not in {"fixed_canonical", "fixed", "canonical", "off"} and not explicit_max_mirna_provided:
        cal_rho_s1, _ = _ec.resolve_effective_stoichiometry_ratio(
            effective_stoich_ratio,
            stoichiometry_mode=stoichiometry_mode,
            tissue_code=tissue_code,
            baseline_tpm=custom_baseline_tpm,
        )
        max_mirna_molecules = max(100, min(_ec.MAX_MIRNA_MOLECULES, int(round(max_mrna_molecules * cal_rho_s1))))
        effective_stoich_ratio = round(max_mirna_molecules / max_mrna_molecules, 8)

    def _matches_preset(p_id: str) -> bool:
        p = _ec.ANALYSIS_PRESET_PROFILES[p_id]
        if matching_mode != p["matchingMode"]:
            return False
        if max_mirna_molecules != int(p["maxMirnaMolecules"]) or max_mrna_molecules != int(p["maxMrnaMolecules"]):
            return False
        if abs(active_mirna_fraction - float(p["activeMirnaFraction"])) > 1e-6:
            return False
        if ago2_loading_mode != p["ago2LoadingMode"] or ago2_pool_mode != p["ago2PoolMode"]:
            return False
        if abs(repression_strength - float(p["repressionStrength"])) > 1e-6:
            return False
        if matching_mode in _ec.CONTINUOUS_MATCHING_MODES:
            expected_sf = str(p.get("continuousSurvivalFormula", DEFAULT_CONTINUOUS_SURVIVAL_FORMULA))
            expected_pb = str(p.get("postBindingEfficacyMode", DEFAULT_POST_BINDING_EFFICACY_MODE))
            expected_cs = str(p.get("closeSiteInteractionMode", DEFAULT_CLOSE_SITE_INTERACTION_MODE))
            expected_gap = int(p.get("stericExclusionGapNt", 0))
            expected_cds = float(p.get("cdsDecoyDemandFraction", 0.0))
            expected_sponge = float(p.get("nonconservedSeedSpongeFraction", 0.0))
            expected_amp = _ec.parse_amplitude_calibration_mode(p.get("amplitudeCalibrationMode", DEFAULT_AMPLITUDE_CALIBRATION_MODE))
            expected_apo = float(p.get("apoAgo2TurnoverRatio", DEFAULT_APO_AGO2_TURNOVER_RATIO))
            expected_stoich = str(p.get("stoichiometryMode", "fixed_canonical")).strip().lower()
            expected_loc_acc = str(p.get("localAccessibilityMode", "off")).strip().lower()
            expected_cal_dg = float(p.get("calibrationDirectGain", CALIBRATED_DEGRADATION_GAIN))
            expected_cal_ig = float(p.get("calibrationIndirectGain", CALIBRATED_INDIRECT_GAIN))
            expected_cds_sp_ov = str(p.get("cdsSpongeOverlapMode", "non_overlapping_r07")).strip().lower()
            eff_gap_chk = int(steric_exclusion_gap_nt) if steric_exclusion_gap_nt is not None else 0
            if (
                continuous_survival_formula != expected_sf
                or post_binding_efficacy_mode != expected_pb
                or bool(raw_masked_targets_opt)
                or close_site_interaction_mode != expected_cs
                or eff_gap_chk != expected_gap
                or abs(cds_decoy_demand_fraction - expected_cds) > 1e-9
                or abs(nonconserved_seed_sponge_fraction - expected_sponge) > 1e-9
                or amplitude_calibration_mode != expected_amp
                or abs(apo_ago2_turnover_ratio - expected_apo) > 1e-6
                or stoichiometry_mode != expected_stoich
                or local_accessibility_mode != expected_loc_acc
                or abs(calibration_direct_gain - expected_cal_dg) > 1e-6
                or abs(calibration_indirect_gain - expected_cal_ig) > 1e-6
                or cds_sponge_overlap_mode != expected_cds_sp_ov
                or abs(
                    unindexed_guide_background_sink
                    - float(p.get("unindexedGuideBackgroundSinkCapacity", DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY))
                )
                > 1e-9
                or unindexed_guide_background_sink_mode != DEFAULT_BACKGROUND_SINK_MODE
            ):
                return False
            eff_ov = _ec.resolve_continuous_physics_config(
                matching_mode,
                site_overlap_mode=site_overlap_mode,
                continuous_survival_formula=continuous_survival_formula,
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
            )["site_overlap_mode"]
            return eff_ov == p.get("siteOverlapMode", "competitive")
        return repression_mode == p.get("repressionMode") and abs(rank_coupling_beta - float(p.get("rankCouplingBeta", 1.5))) <= 1e-6

    if raw_preset in {
        "paper_benchmark_v1_4",
        "paper_benchmark_v1_5",
        "paper_benchmark_v1_6",
        "paper_benchmark_v1_7",
        "paper_benchmark_v1_8",
        "paper_benchmark_v1_9",
        "paper_benchmark_v1_10",
        "paper_benchmark_v1_11",
        "paper_benchmark_v1_12",
        "paper_benchmark_v1_13",
        "paper_benchmark_v1_14",
        "paper_benchmark_v1_15",
        "paper_benchmark_v1_16",
        "paper_benchmark_v1_17",
        "paper_benchmark_v1_18",
        "paper_benchmark_v1_19",
        "paper_benchmark_v1_20",
        "paper_benchmark_v1_22",
        "paper_benchmark_v1_22_2",
        "paper_benchmark_v1_23",
        "paper_benchmark_v1_23_4",
        "paper_benchmark_v1_23_5",
        "paper_benchmark_v1_24_0",
        "paper_benchmark_v1_24_1",
        "paper_benchmark_v1_24_1_lineage_stoich",
        "paper_benchmark_v1_25_0",
        "paper_benchmark_v1_25_0_lineage_stoich",
        "paper_benchmark_v1_25_1",
        "paper_benchmark_v1_25_1_lineage_stoich",
        "paper_benchmark_v1_25_2",
        "paper_benchmark_v1_25_2_lineage_stoich",
        "paper_benchmark_v1_25_3",
        "paper_benchmark_v1_25_3_lineage_stoich",
        "paper_benchmark_v1_25_6",
        "paper_benchmark_v1_25_5",
        "paper_benchmark_v1_25_6_lineage_stoich",
        "paper_benchmark_v1_25_5_lineage_stoich",
        "paper_benchmark_v1_25_4",
        "paper_benchmark_v1_25_4_lineage_stoich",
        "paper_benchmark_v2_0",
        "upregulation_top20_loading_only",
        "direct_repression_depletion_only",
    } and _matches_preset(raw_preset):
        resolved_preset_id = raw_preset
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES[raw_preset]["label"]
    elif _matches_preset("paper_benchmark_v1_25_6"):
        resolved_preset_id = "paper_benchmark_v1_25_6"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_6"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_6_lineage_stoich"):
        resolved_preset_id = "paper_benchmark_v1_25_6_lineage_stoich"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_6_lineage_stoich"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_3"):
        resolved_preset_id = "paper_benchmark_v1_25_3"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_3"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_3_lineage_stoich"):
        resolved_preset_id = "paper_benchmark_v1_25_3_lineage_stoich"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_3_lineage_stoich"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_2"):
        resolved_preset_id = "paper_benchmark_v1_25_2"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_2"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_2_lineage_stoich"):
        resolved_preset_id = "paper_benchmark_v1_25_2_lineage_stoich"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_2_lineage_stoich"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_1"):
        resolved_preset_id = "paper_benchmark_v1_25_1"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_1"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_1_lineage_stoich"):
        resolved_preset_id = "paper_benchmark_v1_25_1_lineage_stoich"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_1_lineage_stoich"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_0"):
        resolved_preset_id = "paper_benchmark_v1_25_0"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_0"]["label"]
    elif _matches_preset("paper_benchmark_v1_25_0_lineage_stoich"):
        resolved_preset_id = "paper_benchmark_v1_25_0_lineage_stoich"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_25_0_lineage_stoich"]["label"]
    elif _matches_preset("paper_benchmark_v1_24_1"):
        resolved_preset_id = "paper_benchmark_v1_24_1"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_24_1"]["label"]
    elif _matches_preset("paper_benchmark_v1_24_1_lineage_stoich"):
        resolved_preset_id = "paper_benchmark_v1_24_1_lineage_stoich"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_24_1_lineage_stoich"]["label"]
    elif _matches_preset("paper_benchmark_v1_24_0"):
        resolved_preset_id = "paper_benchmark_v1_24_0"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_24_0"]["label"]
    elif _matches_preset("paper_benchmark_v1_23_5"):
        resolved_preset_id = "paper_benchmark_v1_23_5"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_23_5"]["label"]
    elif _matches_preset("paper_benchmark_v1_23_4"):
        resolved_preset_id = "paper_benchmark_v1_23_4"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_23_4"]["label"]
    elif _matches_preset("paper_benchmark_v1_23"):
        resolved_preset_id = "paper_benchmark_v1_23"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_23"]["label"]
    elif _matches_preset("paper_benchmark_v1_22_2"):
        resolved_preset_id = "paper_benchmark_v1_22_2"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_22_2"]["label"]
    elif _matches_preset("paper_benchmark_v1_22"):
        resolved_preset_id = "paper_benchmark_v1_22"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_22"]["label"]
    elif _matches_preset("paper_benchmark_v1_20"):
        resolved_preset_id = "paper_benchmark_v1_20"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_20"]["label"]
    elif _matches_preset("paper_benchmark_v1_19"):
        resolved_preset_id = "paper_benchmark_v1_19"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_19"]["label"]
    elif _matches_preset("paper_benchmark_v1_18"):
        resolved_preset_id = "paper_benchmark_v1_18"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_18"]["label"]
    elif _matches_preset("paper_benchmark_v1_17"):
        resolved_preset_id = "paper_benchmark_v1_17"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_17"]["label"]
    elif _matches_preset("paper_benchmark_v1_16"):
        resolved_preset_id = "paper_benchmark_v1_16"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_16"]["label"]
    elif _matches_preset("paper_benchmark_v1_15"):
        resolved_preset_id = "paper_benchmark_v1_15"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_15"]["label"]
    elif _matches_preset("paper_benchmark_v1_14"):
        resolved_preset_id = "paper_benchmark_v1_14"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_14"]["label"]
    elif _matches_preset("paper_benchmark_v1_13"):
        resolved_preset_id = "paper_benchmark_v1_13"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_13"]["label"]
    elif _matches_preset("paper_benchmark_v1_12"):
        resolved_preset_id = "paper_benchmark_v1_12"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_12"]["label"]
    elif _matches_preset("paper_benchmark_v1_11"):
        resolved_preset_id = "paper_benchmark_v1_11"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["paper_benchmark_v1_11"]["label"]
    elif _matches_preset("upregulation_top20_loading_only"):
        resolved_preset_id = "upregulation_top20_loading_only"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["upregulation_top20_loading_only"]["label"]
    elif _matches_preset("direct_repression_depletion_only"):
        resolved_preset_id = "direct_repression_depletion_only"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["direct_repression_depletion_only"]["label"]
    elif _matches_preset("discrete_stable_da"):
        resolved_preset_id = "discrete_stable_da"
        resolved_preset_label = _ec.ANALYSIS_PRESET_PROFILES["discrete_stable_da"]["label"]
    else:
        resolved_preset_id = "custom"
        resolved_preset_label = "カスタム設定 (Custom)"

    raw_iso_ratios = (
        payload.get("geneIsoformRatios")
        if payload.get("geneIsoformRatios") is not None
        else options.get("geneIsoformRatios")
    )
    gene_isoform_ratios: dict[str, float] | None = None
    if isinstance(raw_iso_ratios, str) and raw_iso_ratios.strip():
        s_iso = raw_iso_ratios.strip()
        if s_iso.startswith("{"):
            raw_iso_ratios = json.loads(s_iso)
        else:
            iso_tmp: dict[str, float] = {}
            d_iso = _ec.sniff_dialect(s_iso)
            r_iso = [r for r in csv.reader(io.StringIO(s_iso), d_iso) if any(c.strip() for c in r)]
            st_i = 1 if r_iso and _ec.parse_float(r_iso[0][-1]) is None else 0
            for r_row in r_iso[st_i:]:
                if len(r_row) >= 2:
                    gk_i = _ec.normalize_gene_symbol(r_row[0])
                    gv_i = _ec.parse_float(r_row[1])
                    if gk_i and gv_i is not None:
                        iso_tmp[gk_i] = gv_i
            raw_iso_ratios = iso_tmp
    if isinstance(raw_iso_ratios, dict) and raw_iso_ratios:
        gene_isoform_ratios = {}
        for gk, gv in raw_iso_ratios.items():
            gnorm = _ec.normalize_gene_symbol(str(gk))
            if not gnorm:
                continue
            rval = float(gv)
            if not math.isfinite(rval) or not (0.0 <= rval <= 1.0):
                raise ValueError(f"geneIsoformRatios[{gk!r}] must be in [0.0, 1.0].")
            gene_isoform_ratios[gnorm] = rval

    raw_utr_profiles = (
        payload.get("utrIsoformProfiles")
        if payload.get("utrIsoformProfiles") is not None
        else options.get("utrIsoformProfiles")
    )
    raw_step1_utr_seqs = (
        payload.get("utrSequences")
        if payload.get("utrSequences") is not None
        else (
            payload.get("utrSequencesText")
            if payload.get("utrSequencesText") is not None
            else options.get("utrSequencesText")
        )
    )
    has_step1_seqs = bool(
        raw_step1_utr_seqs is not None and (not isinstance(raw_step1_utr_seqs, str) or raw_step1_utr_seqs.strip())
    )
    utr_isoform_profiles = _ec.parse_utr_isoform_profiles(raw_utr_profiles, allow_share_map_entries=has_step1_seqs)
    step1_utr_consolidation_meta: dict[str, dict[str, Any]] = {}
    step1_utr_seq_entries_saved: list[dict[str, Any]] = []
    if raw_step1_utr_seqs is not None and (not isinstance(raw_step1_utr_seqs, str) or raw_step1_utr_seqs.strip()):
        parsed_step1_utr_seqs = _ec.parse_utr_sequences_payload(raw_step1_utr_seqs)
        if parsed_step1_utr_seqs:
            step1_utr_seq_entries_saved = [dict(x) for x in parsed_step1_utr_seqs]
            _, utr_isoform_profiles, step1_utr_consolidation_meta = _ec.consolidate_gene_utr_sequence_isoforms(
                parsed_step1_utr_seqs,
                utr_isoform_profiles=utr_isoform_profiles,
                gene_isoform_ratios=gene_isoform_ratios,
            )

    raw_site_ratios = (
        payload.get("siteIsoformRatios")
        if payload.get("siteIsoformRatios") is not None
        else options.get("siteIsoformRatios")
    )
    site_isoform_ratios = _ec.parse_site_isoform_ratios(raw_site_ratios)

    raw_site_aff_ov = (
        payload.get("siteAffinityOverrides")
        if payload.get("siteAffinityOverrides") is not None
        else options.get("siteAffinityOverrides")
    )
    site_affinity_overrides = _ec.parse_site_affinity_overrides(raw_site_aff_ov)
    _ec.validate_site_affinity_overrides_against_utr_profiles(
        site_affinity_overrides,
        utr_isoform_profiles,
        step1_utr_consolidation_meta,
        context_label="run_analysis",
    )

    requested_seed = options.get("randomSeed")
    if requested_seed not in {None, ""}:
        explicit_seed: int | None = int(requested_seed)
        if explicit_seed < 0 or explicit_seed > _ec.MAX_RANDOM_SEED:
            raise ValueError(f"randomSeed must be between 0 and {_ec.MAX_RANDOM_SEED}.")
    else:
        explicit_seed = None

    _ = (file_text, file_name, input_digest)
    job_id = uuid.uuid4().hex
    result_dir = results_root / job_id

    with _ec._open_pinned_reference_snapshot(db_path) as (conn, _pinned_bundle, db_content_hash):
        if step1_utr_consolidation_meta and utr_isoform_profiles:
            _ec._annotate_verified_db_sites_on_utr_profiles(
                conn,
                _pinned_bundle,
                utr_isoform_profiles,
                step1_utr_consolidation_meta,
            )
        (
            custom_baseline_tpm,
            custom_baseline_label,
            baseline_warnings,
            baseline_zero_genes,
            rna_input_provenance,
        ) = _ec.parse_baseline_rna_payload_with_provenance(
            payload,
            transient_baseline_path=transient_baseline_path,
            transient_baseline_label=transient_baseline_label,
        )
        tcat_row = conn.execute(
            "SELECT display_name FROM tissue_catalog WHERE tissue_code = ?",
            (tissue_code,),
        ).fetchone()
        tissue_label = str(tcat_row["display_name"]) if tcat_row is not None and tcat_row["display_name"] else tissue_code
        condition_label = "正常組織 (Normal)" if condition == "normal" else "がん・腫瘍 (Cancer)"
        profile = _ec.get_profile(conn, tissue_code, condition)
        if profile is None and custom_baseline_tpm is None:
            raise ValueError(
                f"No mRNA expression profile is loaded for {tissue_code}/{condition}. "
                "Import HPA/GTEx/TCGA expression data or upload a custom Control RNA-seq TPM CSV."
            )
        profile_id = int(profile["profile_id"]) if profile is not None else 0
        if custom_baseline_tpm is not None:
            profile_source = f"Custom Control RNA-seq ({custom_baseline_label}: {len(custom_baseline_tpm)} genes)"
        else:
            assert profile is not None
            profile_source = str(profile["source_name"])
            baseline_zero_genes = [
                str(r[0])
                for r in conn.execute(
                    "SELECT gene_symbol FROM mrna_expression WHERE profile_id = ? AND tpm <= 0 ORDER BY gene_symbol",
                    (profile_id,),
                ).fetchall()
            ]
            rna_input_provenance = {
                "hasHeader": True,
                "selectedGeneColumn": "gene_symbol",
                "selectedValueColumn": "tpm",
                "selectedLengthColumn": None,
                "requestedInputUnit": "tpm",
                "detectedInputUnit": "tpm",
                "conversionFormula": "reference_db_molar_tpm_1e6",
                "candidateValueColumns": ["tpm"],
            }

        baseline_ago2_ip_prov: dict[str, Any] | None = None
        raw_base_ip_spec = payload.get("baselineAgo2Ip")
        explicit_biochemical_occ_measured = bool(
            raw_obs_occ_opt not in (None, "")
            or (isinstance(raw_base_ip_spec, dict) and raw_base_ip_spec.get("observedCellularAgo2OccupancyFraction") not in (None, ""))
        )
        caller_set_active_frac = bool(
            explicit_biochemical_occ_measured
            or payload.get("activeMirnaFraction") not in (None, "")
            or options.get("activeMirnaFraction") not in (None, "")
        )
        baseline_occ_observed = explicit_biochemical_occ_measured
        ago2_ip_baseline_pinned = False
        if input_type == "ago2_ip":
            base_ip_res = _ec.parse_baseline_ago2_ip_payload(
                conn,
                payload,
                raw_base_ip_spec=raw_base_ip_spec,
                transient_input_path=transient_input_path,
                transient_source_label=transient_source_label,
                default_cellular_occupancy=active_mirna_fraction,
                # Strictly distinguish biochemically assayed holo-AGO2 occupancy (`P1-06`) from numeric `activeMirnaFraction` prior!
                explicit_occupancy_measured=explicit_biochemical_occ_measured,
            )
            raw_mirna_weights = dict(base_ip_res["weights"])
            # Post-loading AGO2-IP measurements represent already-loaded RISC and NEVER pass through supply-to-loading 5'-nt/w^0.72 calibration!
            mirna_weights = dict(raw_mirna_weights)
            ago2_loading_mode = "linear"
            active_mirna_fraction = float(base_ip_res["appliedCellularOccupancy"])
            baseline_occ_observed = bool(explicit_biochemical_occ_measured and base_ip_res["cellularOccupancyObserved"])
            ago2_ip_baseline_pinned = bool(caller_set_active_frac or baseline_occ_observed)
            baseline_ago2_ip_prov = dict(base_ip_res["provenance"])
            baseline_ago2_ip_prov["biochemicalOccupancyAssayed"] = explicit_biochemical_occ_measured
            baseline_ago2_ip_prov["cellularOccupancyObserved"] = baseline_occ_observed
            if not explicit_biochemical_occ_measured:
                base_ip_res["warnings"].append(
                    "AGO2-IP未測定占有率注意 [ago2_ip_occupancy_prior_assumed]: AGO2-IPリード比は装填組成のみを測定し細胞内holo/apo-AGO2比率を含まないため、"
                    f"observedCellularAgo2OccupancyFraction 未指定につきモデル仮定値 ({active_mirna_fraction:.2f}) を使用しました。"
                )
            warnings = list(baseline_warnings) + list(base_ip_res["warnings"])
            input_parse = _ec.MirnaInputParseResult(
                rows=[
                    _ec.MirnaInputRow(raw_name=k_ip, canonical_name=k_ip, value=float(v_ip))
                    for k_ip, v_ip in sorted(raw_mirna_weights.items())
                    if float(v_ip) > 0.0
                ],
                warnings=list(base_ip_res["warnings"]),
                input_format=str(base_ip_res["inputFormat"]),
                source_label=str(base_ip_res["sourceLabel"]),
            )
        else:
            input_parse = _ec.parse_mirna_payload(
                conn,
                payload,
                transient_input_path=transient_input_path,
                transient_source_label=transient_source_label,
            )
            parsed_rows = input_parse.rows
            warnings = list(baseline_warnings) + list(input_parse.warnings)

            by_mirna_vals: dict[str, list[float]] = {}
            for row in parsed_rows:
                by_mirna_vals.setdefault(row.canonical_name, []).append(float(row.value))
            raw_mirna_weights = {
                cname: math.fsum(by_mirna_vals[cname]) for cname in sorted(by_mirna_vals)
            }
            mirna_weights = _ec.calibrate_mirna_weights_for_ago2(conn, raw_mirna_weights, ago2_loading_mode)

        # Canonical content signature: completely invariant to filename, row order, whitespace, and CSV/TSV format!
        sig_hasher = hashlib.sha256()
        sig_hasher.update(f"v2|{tissue_code}|{condition}|{input_type}\n".encode("utf-8"))
        for cname in sorted(raw_mirna_weights):
            sig_hasher.update(f"m:{cname}={raw_mirna_weights[cname]:.10g}\n".encode("utf-8"))
        if custom_baseline_tpm is not None:
            for gname in sorted(custom_baseline_tpm):
                sig_hasher.update(f"g:{gname}={custom_baseline_tpm[gname]:.8f}\n".encode("utf-8"))
            for zname in sorted(baseline_zero_genes):
                sig_hasher.update(f"z:{zname}\n".encode("utf-8"))
        else:
            sig_hasher.update(f"profile_id:{profile_id}\n".encode("utf-8"))
        input_signature = sig_hasher.hexdigest()

        seed = (
            explicit_seed
            if explicit_seed is not None
            else (int(input_signature[:12], 16) % (_ec.MAX_RANDOM_SEED + 1))
        )

        if (
            custom_baseline_tpm is not None
            and len(custom_baseline_tpm) < 2500
            and (max_mrna_molecules / max(1, len(custom_baseline_tpm))) > 150.0
            and effective_stoich_ratio < 0.08
        ):
            warnings.append(
                f"Stoichiometry panel-dilution notice: Control RNA-seq contains {len(custom_baseline_tpm)} expressed genes "
                f"(partial panel vs ~15,000-20,000 whole-transcriptome genes), assigning ~{max_mrna_molecules / max(1, len(custom_baseline_tpm)):.0f} "
                f"virtual mRNA copies/gene at miRNA:mRNA ratio {effective_stoich_ratio:.4f} ({max_mirna_molecules}:{max_mrna_molecules}). "
                "Consider running stoichiometry-sensitivity or scaling stoichiometryRatio / maxMrnaMolecules to panel size."
            )

        base_mirna_weight_sum = math.fsum(max(0.0, float(v)) for v in mirna_weights.values())
        utr_usage_mode = _ec.determine_utr_usage_mode(
            conn,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
        )
        masked_target_mirnas = _ec.parse_masked_target_mirnas(conn, raw_masked_targets_opt)
        _sync_bundle, db_content_hash = _ec._get_synchronized_db_bundle_and_hash(conn)

        eff_model_cfg_a, eff_model_cfg_hash_a = _ec.build_effective_model_config_and_hash(
            matching_mode=matching_mode,
            site_overlap_mode=site_overlap_mode,
            continuous_survival_formula=continuous_survival_formula,
            coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
            post_binding_efficacy_mode=post_binding_efficacy_mode,
            masked_target_mirnas=masked_target_mirnas,
            masked_site_keys=masked_site_keys,
            close_site_interaction_mode=close_site_interaction_mode,
            steric_exclusion_gap_nt=steric_exclusion_gap_nt,
            unindexed_guide_background_sink=unindexed_guide_background_sink,
            unindexed_guide_background_sink_mode=unindexed_guide_background_sink_mode,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
            site_affinity_overrides=site_affinity_overrides,
            repression_strength=repression_strength,
            repression_mode=repression_mode,
            rank_coupling_beta=rank_coupling_beta,
            ago2_loading_mode=ago2_loading_mode,
            ago2_pool_mode=ago2_pool_mode,
            active_mirna_fraction=active_mirna_fraction,
            cellular_occupancy_observed=baseline_occ_observed,
            max_mirna_molecules=max_mirna_molecules,
            max_mrna_molecules=max_mrna_molecules,
            input_type=input_type,
            profile_id=profile_id,
            random_seed=seed,
            cds_decoy_demand_fraction=cds_decoy_demand_fraction,
            nonconserved_seed_sponge_fraction=nonconserved_seed_sponge_fraction,
            amplitude_calibration_mode=amplitude_calibration_mode,
            apo_ago2_turnover_ratio=apo_ago2_turnover_ratio,
            stoichiometry_mode=stoichiometry_mode,
            local_accessibility_mode=local_accessibility_mode,
            calibration_direct_gain=calibration_direct_gain,
            calibration_indirect_gain=calibration_indirect_gain,
            cds_sponge_overlap_mode=cds_sponge_overlap_mode,
        )

        fixed_loaded_risc_a: dict[str, float] | None = None
        pin_solver_a = bool(baseline_occ_observed or ago2_ip_baseline_pinned)
        if pin_solver_a and matching_mode in _ec.CONTINUOUS_MATCHING_MODES and base_mirna_weight_sum > 0.0:
            rho_a = float(max_mirna_molecules) / max(1.0, float(max_mrna_molecules))
            fixed_loaded_risc_a = {
                m_k: rho_a * float(active_mirna_fraction) * (max(0.0, float(v_k)) / base_mirna_weight_sum)
                for m_k, v_k in sorted(mirna_weights.items())
                if float(v_k) > 0.0
            }

        skip_disk_csv_s1 = _ec.parse_bool_flag(payload.get("_skipDiskCsv") or options.get("_skipDiskCsv"), default=False)
        in_mem_only_s1 = _ec.parse_bool_flag(payload.get("_inMemoryOnlyState") or options.get("_inMemoryOnlyState"), default=False)
        raw_init_ff_s1 = payload.get("_initialFFreeByGuide") or options.get("_initialFFreeByGuide")
        init_ff_s1: dict[str, float] | None = (
            {str(k): float(v) for k, v in raw_init_ff_s1.items() if float(v) > 0.0}
            if isinstance(raw_init_ff_s1, dict) and raw_init_ff_s1
            else None
        )

        simulation = _ec.simulate_expression_profile(
            conn,
            profile_id=profile_id,
            input_type=input_type,
            mirna_weights=mirna_weights,
            matching_mode=matching_mode,
            max_mirna_molecules=max_mirna_molecules,
            max_mrna_molecules=max_mrna_molecules,
            active_mirna_fraction=active_mirna_fraction,
            observed_cellular_occupancy_measured=pin_solver_a,
            fixed_loaded_risc_by_mirna=fixed_loaded_risc_a,
            repression_strength=repression_strength,
            repression_mode=repression_mode,
            rank_coupling_beta=rank_coupling_beta,
            ago2_pool_mode=ago2_pool_mode,
            seed=seed,
            baseline_tpm=custom_baseline_tpm,
            raw_mirna_weights=raw_mirna_weights,
            continuous_survival_formula=continuous_survival_formula,
            coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
            is_baseline_state=True,
            close_site_interaction_mode=close_site_interaction_mode,
            steric_exclusion_gap_nt=steric_exclusion_gap_nt,
            unindexed_guide_background_sink=unindexed_guide_background_sink,
            unindexed_guide_background_sink_mode=unindexed_guide_background_sink_mode,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
            base_mirna_weight_sum=base_mirna_weight_sum,
            site_overlap_mode=site_overlap_mode,
            post_binding_efficacy_mode=post_binding_efficacy_mode,
            masked_target_mirnas=masked_target_mirnas,
            masked_site_keys=masked_site_keys,
            physical_site_affinity_overrides=site_affinity_overrides,
            include_coupled_snapshot=(matching_mode in {"continuous_langmuir", "target_depletion_only"}),
            include_match_rows=(not skip_disk_csv_s1),
            apo_ago2_turnover_ratio=apo_ago2_turnover_ratio,
            cds_decoy_demand_fraction=cds_decoy_demand_fraction,
            nonconserved_seed_sponge_fraction=nonconserved_seed_sponge_fraction,
            tissue_code=tissue_code,
            local_accessibility_mode=local_accessibility_mode,
            cds_sponge_overlap_mode=cds_sponge_overlap_mode,
            initial_f_free_by_guide=init_ff_s1,
        )
        snap_a_step1 = simulation.pop("_coupled_solver_snapshot", None)
        _ec.cache_coupled_snap_a_in_memory(job_id, eff_model_cfg_hash_a, db_content_hash, snap_a_step1)
        warnings.extend(simulation["warnings"])

        expression_rows = simulation["expression_rows"]
        match_rows = simulation["match_rows"]
        normalized_rows = simulation["normalized_rows"]
        matching_diagnostics = simulation["matching_diagnostics"]
        sim_summary = simulation["summary"]
        realized_active_frac = float(
            matching_diagnostics.get("realized_active_mirna_fraction", active_mirna_fraction)
        )
        active_frac_capped = bool(matching_diagnostics.get("active_mirna_fraction_capped", False))
        realized_rep_mode = str(matching_diagnostics.get("repression_mode", repression_mode))
        realized_rank_beta = matching_diagnostics.get("rank_coupling_beta", rank_coupling_beta)
        realized_overlap_mode = str(matching_diagnostics.get("site_overlap_mode", "not_applicable"))
        if active_frac_capped:
            warnings.append(
                f"連続平衡ソルバーの実効稼働率上限注記: 指定された稼働AGO2比率 ({active_mirna_fraction * 100:.0f}%) は"
                f"飽和装填定数 K_load > 0 を保つため実効 {realized_active_frac * 100:.0f}% に制限して計算しました。"
            )

        data_a_rows, correction_r, data_a_map, data_a_summary = _ec.compute_correction_and_data_a(expression_rows)
        baseline_tpm_map = {str(row["Gene_Symbol"]): float(row["original_tpm"]) for row in expression_rows}

        if not skip_disk_csv_s1:
            _ec.write_csv(
                result_dir / "data_a.csv",
                [
                    "Gene_Symbol",
                    "dataA_tpm",
                    "correction_R",
                    "matched_state_tpm",
                    "baseline_tpm",
                    "absolute_tpm_difference",
                    "baseline_molecule_units",
                    "matched_molecule_units",
                    "virtual_count",
                    "matched_molecules",
                    "matched_fraction",
                ],
                data_a_rows,
            )
            _ec.write_csv(
                result_dir / "match_pairs.csv",
                [
                    "miRNA_rank",
                    "miRNA",
                    "Gene_Symbol",
                    "mRNA_molecule_rank",
                    "mRNA_expression_rank",
                    "TargetScan_family",
                    "TargetScan_site_count",
                    "TargetScan_candidate_rank",
                    "Representative_Transcript_ID",
                    "TargetScan_site_types",
                    "TargetScan_utr_span",
                    "Isoform_usage_ratio",
                ],
                match_rows,
            )
            _ec.write_csv(
                result_dir / "normalized_mirna.csv",
                [
                    "miRNA",
                    "raw_input_expression",
                    "input_expression",
                    "virtual_molecules",
                    "active_virtual_molecules",
                    "matched_virtual_molecules",
                    "targetscan_family",
                    "db_target_count",
                    "db_target_coverage_status",
                    "expressed_target_count",
                    "target_coverage_status",
                ],
                normalized_rows,
            )
            _ec.write_csv(
                result_dir / "matching_diagnostics.csv",
                [
                    "matching_mode",
                    "rank_coupling_beta",
                    "repression_mode",
                    "proposals",
                    "rejections",
                    "unmatched_mirna_molecules",
                    "blocking_pairs_checked",
                    "blocking_pairs",
                    "saturated_genes",
                ],
                [
                    {
                        "matching_mode": matching_diagnostics.get("matching_mode"),
                        "rank_coupling_beta": matching_diagnostics.get("rank_coupling_beta", rank_coupling_beta),
                        "repression_mode": matching_diagnostics.get("repression_mode", repression_mode),
                        "proposals": matching_diagnostics.get("proposals"),
                        "rejections": matching_diagnostics.get("rejections"),
                        "unmatched_mirna_molecules": matching_diagnostics.get("unmatched_mirna_molecules"),
                        "blocking_pairs_checked": matching_diagnostics.get("blocking_pairs_checked"),
                        "blocking_pairs": matching_diagnostics.get("blocking_pairs"),
                        "saturated_genes": matching_diagnostics.get("saturated_genes", 0),
                    }
                ],
            )

        target_sources = {
            str(row[0])
            for row in conn.execute("SELECT DISTINCT source FROM target_prediction")
        }
        synthetic_demo = (
            custom_baseline_tpm is None
            and profile is not None
            and target_sources == {"demo"}
            and str(profile["source_name"]).startswith("demo ")
        )
        if synthetic_demo:
            attribution_rows = [
                {
                    "provider": "MiRAGE",
                    "dataset": "Synthetic demonstration fixture",
                    "role": "Non-biological local workflow demonstration",
                    "source_url": "",
                    "terms_or_citation_url": "",
                    "licence_scope": (
                        "Synthetic identifiers, sequences, scores, and expression values; "
                        "no TargetScan, HPA, TCGA, miRBase, or MirGeneDB records"
                    ),
                }
            ]
        else:
            mrna_attribution = (
                {
                    "provider": "User Input",
                    "dataset": profile_source,
                    "role": "Sample-specific baseline Control mRNA expression profile",
                    "source_url": "",
                    "terms_or_citation_url": "",
                    "licence_scope": "User-provided input; governed by user's data authorization",
                }
                if custom_baseline_tpm is not None
                else {
                    "provider": "Human Protein Atlas",
                    "dataset": str(profile["source_name"]) if profile is not None else profile_source,
                    "role": "Tissue-specific mRNA expression profile",
                    "source_url": str(
                        (profile["source_url"] if profile is not None else "")
                        or "https://www.proteinatlas.org/about/download"
                    ),
                    "terms_or_citation_url": "https://www.proteinatlas.org/about/licence",
                    "licence_scope": (
                        "HPA copyrightable database content is CC BY 4.0; "
                        "incorporated third-party terms may also apply"
                    ),
                }
            )
            attribution_rows = [
                {
                    "provider": "TargetScan",
                    "dataset": "TargetScanHuman 8.0 default predictions",
                    "role": "miRNA family membership, target eligibility, and multi-site context++ scoring",
                    "source_url": "https://www.targetscan.org/vert_80/",
                    "terms_or_citation_url": "https://www.targetscan.org/faqs.Release_8.html",
                    "licence_scope": (
                        "Research use with citation per TargetScan FAQ; "
                        "not covered by the MiRAGE MIT License"
                    ),
                },
                mrna_attribution,
                {
                    "provider": "miRBase",
                    "dataset": "miRNA identifiers represented in TargetScanHuman 8.0",
                    "role": "Canonical miRNA nomenclature",
                    "source_url": "https://www.mirbase.org/",
                    "terms_or_citation_url": "https://www.mirbase.org/download/CURRENT/LICENSE/",
                    "licence_scope": "Public domain per miRBase LICENSE",
                },
            ]
        legacy_count = conn.execute("SELECT COUNT(*) FROM mirna_legacy_name_map").fetchone()[0]
        if legacy_count and not synthetic_demo:
            attribution_rows.append(
                {
                    "provider": "MirGeneDB",
                    "dataset": "MirGeneDB 3.0 human mature miRNA compatibility map",
                    "role": "Legacy input-name and sequence compatibility",
                    "source_url": "https://mirgenedb.org/download",
                    "terms_or_citation_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6943042/",
                    "licence_scope": (
                        "CC0 per the MirGeneDB publication; "
                        "not a MiRAGE output naming source"
                    ),
                }
            )
        if not skip_disk_csv_s1:
            _ec.write_csv(
                result_dir / "data_attribution.csv",
                [
                    "provider",
                    "dataset",
                    "role",
                    "source_url",
                    "terms_or_citation_url",
                    "licence_scope",
                ],
                attribution_rows,
            )

        state_obj_s1: dict[str, Any] = {
            "jobId": job_id,
                "toolName": _ec.TOOL_NAME,
                "modelVersion": _ec.MODEL_VERSION,
                "analysisStateSchemaVersion": _ec.ANALYSIS_STATE_SCHEMA_VERSION,
                "createdAt": _ec.utc_now(),
                "tissue": tissue_code,
                "tissueLabel": tissue_label,
                "condition": condition,
                "conditionLabel": condition_label,
                "inputType": input_type,
                "inputFormat": input_parse.input_format,
                "inputSource": input_parse.source_label,
                "mirnaNamingScheme": _ec.MIRNA_NAMING_SCHEME,
                "presetProfile": resolved_preset_id,
                "presetProfileLabel": resolved_preset_label,
                "matchingMode": matching_mode,
                "siteOverlapMode": site_overlap_mode,
                "realizedSiteOverlapMode": realized_overlap_mode,
                "continuousSurvivalFormula": continuous_survival_formula,
                "coupledKineticCalibrationMode": coupled_kinetic_calibration_mode,
                "postBindingEfficacyMode": post_binding_efficacy_mode,
                "maskedTargetMirnas": sorted(masked_target_mirnas) if masked_target_mirnas else [],
                "effectiveModelConfig": eff_model_cfg_a,
                "effectiveModelConfigHash": eff_model_cfg_hash_a,
                "closeSiteInteractionMode": close_site_interaction_mode,
                "stericExclusionGapNt": steric_exclusion_gap_nt,
                "unindexedGuideBackgroundSinkCapacity": unindexed_guide_background_sink,
                "unindexedGuideBackgroundSinkMode": unindexed_guide_background_sink_mode,
                "utrUsageMode": utr_usage_mode,
                "utrIsoformProfilesProvided": bool(utr_isoform_profiles),
                "siteIsoformRatiosProvided": bool(site_isoform_ratios),
                "geneIsoformRatiosProvided": bool(gene_isoform_ratios),
                "profileId": profile_id,
                "profileSource": profile_source,
                "customBaselineUsed": custom_baseline_tpm is not None,
                "maxMirnaMolecules": max_mirna_molecules,
                "maxMrnaMolecules": max_mrna_molecules,
                "stoichiometryRatio": effective_stoich_ratio,
                "activeMirnaFraction": active_mirna_fraction,
                "baselineCellularOccupancyObserved": baseline_occ_observed,
                "ago2IpBaselinePinnedToActiveFraction": ago2_ip_baseline_pinned,
                "explicitOccupancyMeasured": explicit_biochemical_occ_measured,
                "cdsDecoyDemandFraction": cds_decoy_demand_fraction,
                "nonconservedSeedSpongeFraction": nonconserved_seed_sponge_fraction,
                "amplitudeCalibrationMode": amplitude_calibration_mode,
                "stoichiometryMode": stoichiometry_mode,
                "localAccessibilityMode": local_accessibility_mode,
                "calibrationDirectGain": calibration_direct_gain,
                "calibrationIndirectGain": calibration_indirect_gain,
                "cdsSpongeOverlapMode": cds_sponge_overlap_mode,
                "realizedActiveMirnaFraction": realized_active_frac,
                "activeMirnaFractionCapped": active_frac_capped,
                "repressionStrength": repression_strength,
                "repressionMode": repression_mode,
                "realizedRepressionMode": realized_rep_mode,
                "ago2LoadingMode": ago2_loading_mode,
                "ago2PoolMode": ago2_pool_mode,
                "rankCouplingBeta": rank_coupling_beta,
                "realizedRankCouplingBeta": realized_rank_beta,
                "randomSeed": seed,
                "inputSignature": input_signature,
                "dbContentHash": db_content_hash,
                "codeProvenanceVersion": _ec.CODE_PROVENANCE_VERSION,
                "rnaInputProvenance": rna_input_provenance,
                "geneIsoformRatios": gene_isoform_ratios,
                "utrIsoformProfiles": utr_isoform_profiles,
                "utrSequenceEntries": step1_utr_seq_entries_saved if step1_utr_seq_entries_saved else None,
                "utrConsolidationMeta": step1_utr_consolidation_meta if step1_utr_consolidation_meta else None,
                "siteIsoformRatios": site_isoform_ratios,
                "siteAffinityOverrides": _ec._serialize_site_affinity_overrides(site_affinity_overrides),
                "maskedSiteKeys": _ec._serialize_masked_site_keys(masked_site_keys),
                "rawMirnaWeights": raw_mirna_weights,
                "mirnaWeights": mirna_weights,
                "baseMirnaWeightSum": base_mirna_weight_sum,
                "baselineAgo2IpMeasurement": baseline_ago2_ip_prov,
                "baselineTpm": baseline_tpm_map,
                "baselineMeasuredZeroGenes": baseline_zero_genes,
                "correctionR": correction_r,
                "dataA": data_a_map,
                "matchedCountsDataA": simulation["matched_counts_by_gene"],
                "repressionSumsDataA": simulation["repression_sums_by_gene"],
                "repressionByGeneMirnaDataA": simulation["repression_by_gene_mirna"],
                "boundAgo2DataA": simulation["bound_ago2_by_gene"],
                "boundAgo2ByGeneMirnaDataA": simulation["bound_ago2_by_gene_mirna"],
                "counterfactualGeneSitesDataA": simulation.get("counterfactual_gene_state"),
                "survivalBoundsDataA": simulation.get("survival_bounds_by_gene"),
                "survivalFactorDataA": simulation.get("survival_factor"),
                "perGuideEquilibriumDataA": simulation.get("per_guide_equilibrium"),
                "compactEquilibriumDataA": _ec.build_compact_equilibrium_vector_summary(
                    simulation.get("per_guide_equilibrium") or {}
                ),
                "apoAgo2TurnoverRatio": apo_ago2_turnover_ratio,
                "baselineSubpopCalibrationDataA": simulation.get("baseline_subpop_calibration_by_gene"),
                "adoptedSiteKdProvenanceDataA": simulation.get("adopted_site_kd_provenance_by_gene"),
                "ago2PoolCoverageSummary": simulation.get("ago2_pool_coverage_summary"),
                "activeCountsByMirnaDataA": simulation["active_counts_by_mirna"],
                "continuousActiveByMirnaDataA": simulation.get("continuous_active_by_mirna"),
                "correctedVirtualMrnaMoleculesDataA": sim_summary["correctedVirtualMrnaMolecules"],
                "rawInputRetained": False,
        }
        if not in_mem_only_s1:
            _ec.write_analysis_state(results_root, job_id, state_obj_s1)

        # Release the pinned read mark and write job audit telemetry outside `reference.sqlite` (`P3-01`: strict read-only DB!)
        if conn.in_transaction:
            conn.execute("COMMIT")
        completed_ts = _ec.utc_now()
        if not in_mem_only_s1:
            try:
                audit_jsonl = results_root / "analysis_jobs_audit.jsonl"
                audit_line = json.dumps(
                    {
                        "jobId": job_id,
                        "tissueCode": tissue_code,
                        "condition": condition,
                        "inputType": input_type,
                        "status": "completed",
                        "warningCount": len(warnings),
                        "matchedPairs": len(match_rows),
                        "completedAt": completed_ts,
                        "resultDir": str(result_dir),
                    },
                    ensure_ascii=False,
                    separators=(",", ":"),
                )
                with audit_jsonl.open("a", encoding="utf-8") as afh:
                    afh.write(audit_line + "\n")
            except OSError:
                pass
        if os.environ.get("MIRAGE_RECORD_DB_JOB_AUDIT") == "1":
            try:
                conn.execute("BEGIN IMMEDIATE")
                conn.execute(
                    """
                    INSERT INTO analysis_job (
                      job_id, tissue_code, condition, input_type, status, warning_count,
                      matched_pairs, completed_at, result_dir
                    )
                    VALUES (?, ?, ?, ?, 'completed', ?, ?, ?, ?)
                    """,
                    (
                        job_id,
                        tissue_code,
                        condition,
                        input_type,
                        len(warnings),
                        len(match_rows),
                        completed_ts,
                        str(result_dir),
                    ),
                )
                conn.execute("COMMIT")
            except sqlite3.OperationalError as exc:
                if conn.in_transaction:
                    conn.execute("ROLLBACK")
                if "readonly" not in str(exc).lower():
                    raise

        top_matched_rows = sorted(
            [row for row in data_a_rows if int(row["matched_molecules"]) > 0],
            key=lambda row: (-int(row["matched_molecules"]), -float(row["matched_fraction"]), row["Gene_Symbol"]),
        )[:25]
        top_matched = [
            {
                "Gene_Symbol": row["Gene_Symbol"],
                "dataA_tpm": row["dataA_tpm"],
                "matched_state_tpm": row["matched_state_tpm"],
                "correction_R": round(float(row["correction_R"]), 6),
                "matched_molecules": int(row["matched_molecules"]),
                "virtual_count": int(row["virtual_count"]),
                "matched_fraction": row["matched_fraction"],
            }
            for row in top_matched_rows
        ]

        files = {
            name: f"/api/results/{job_id}/{name}"
            for name in [
                "data_a.csv",
                "match_pairs.csv",
                "normalized_mirna.csv",
                "matching_diagnostics.csv",
                "data_attribution.csv",
            ]
        }
        out_s1: dict[str, Any] = {
            "jobId": job_id,
            "toolName": _ec.TOOL_NAME,
            "status": "completed",
            "createdAt": _ec.utc_now(),
            "tissue": tissue_code,
            "tissueLabel": tissue_label,
            "condition": condition,
            "conditionLabel": condition_label,
            "profileSource": profile_source,
            "customBaselineUsed": custom_baseline_tpm is not None,
            "inputType": input_type,
            "inputFormat": input_parse.input_format,
            "mirnaNamingScheme": _ec.MIRNA_NAMING_SCHEME,
            "modelVersion": _ec.MODEL_VERSION,
            "analysisStateSchemaVersion": _ec.ANALYSIS_STATE_SCHEMA_VERSION,
            "codeProvenanceVersion": _ec.CODE_PROVENANCE_VERSION,
            "inputSignature": input_signature,
            "dbContentHash": db_content_hash,
            "effectiveModelConfig": eff_model_cfg_a,
            "effectiveModelConfigHash": eff_model_cfg_hash_a,
            "executedEffectiveModelConfigHash": eff_model_cfg_hash_a,
            "ago2IpMeasurementProvenance": baseline_ago2_ip_prov,
            "utrUsageMode": utr_usage_mode,
            "rnaInputProvenance": rna_input_provenance,
            "randomSeed": seed,
            "inputMirnaNames": sorted(mirna_weights, key=lambda item: (-mirna_weights[item], item)),
            "summary": {
                "tissue": tissue_code,
                "tissueLabel": tissue_label,
                "condition": condition,
                "conditionLabel": condition_label,
                "profileSource": profile_source,
                "customBaselineUsed": custom_baseline_tpm is not None,
                "inputMirnas": len(mirna_weights),
                "presetProfile": resolved_preset_id,
                "presetProfileLabel": resolved_preset_label,
                "matchingMode": matching_mode,
                "mirnaVirtualMolecules": sim_summary["mirnaVirtualMolecules"],
                "stoichiometryRatio": sim_summary["stoichiometryRatio"],
                "activeStoichiometryRatio": sim_summary["activeStoichiometryRatio"],
                "activeMirnaFraction": active_mirna_fraction,
                "baselineCellularOccupancyObserved": baseline_occ_observed,
                "ago2IpBaselinePinnedToActiveFraction": ago2_ip_baseline_pinned,
                "explicitOccupancyMeasured": explicit_biochemical_occ_measured,
                "cdsDecoyDemandFraction": cds_decoy_demand_fraction,
                "nonconservedSeedSpongeFraction": nonconserved_seed_sponge_fraction,
                "amplitudeCalibrationMode": amplitude_calibration_mode,
                "stoichiometryMode": stoichiometry_mode,
                "localAccessibilityMode": local_accessibility_mode,
                "calibrationDirectGain": calibration_direct_gain,
                "calibrationIndirectGain": calibration_indirect_gain,
                "cdsSpongeOverlapMode": cds_sponge_overlap_mode,
                "realizedActiveMirnaFraction": realized_active_frac,
                "activeMirnaFractionCapped": active_frac_capped,
                "activeMirnaMolecules": sim_summary["activeMirnaMolecules"],
                "ago2PoolMode": ago2_pool_mode,
                "repressionStrength": repression_strength,
                "repressionMode": repression_mode,
                "realizedRepressionMode": realized_rep_mode,
                "ago2LoadingMode": ago2_loading_mode,
                "rankCouplingBeta": rank_coupling_beta,
                "realizedRankCouplingBeta": realized_rank_beta,
                "siteOverlapMode": site_overlap_mode,
                "realizedSiteOverlapMode": realized_overlap_mode,
                "continuousSurvivalFormula": continuous_survival_formula,
                "unindexedGuideBackgroundSinkCapacity": unindexed_guide_background_sink,
                "unindexedGuideBackgroundSinkMode": unindexed_guide_background_sink_mode,
                "utrUsageMode": utr_usage_mode,
                "utrIsoformProfilesProvided": bool(utr_isoform_profiles),
                "siteIsoformRatiosProvided": bool(site_isoform_ratios),
                "geneIsoformRatiosProvided": bool(gene_isoform_ratios),
                "referenceGenes": sim_summary["referenceGenes"],
                "mrnaVirtualMolecules": max_mrna_molecules,
                "matchedPairs": sim_summary["matchedPairs"],
                "genesWithMatches": sim_summary["genesWithMatches"],
                "predictionCoveredInputMirnas": sim_summary["predictionCoveredInputMirnas"],
                "dbUnindexedInputMirnas": sim_summary["dbUnindexedInputMirnas"],
                "sampleUnexpressedTargetInputMirnas": sim_summary["sampleUnexpressedTargetInputMirnas"],
                "dataAGenes": len(data_a_rows),
                "dataATpmTotal": round(data_a_summary["dataATpmTotal"], 6),
                "dataAMaxAbsTpmDifference": round(data_a_summary["dataAMaxAbsTpmDifference"], 12),
                "dataACalibrationNote": (
                    "Data A reconstructs baseline_tpm by algebraic identity (R_g = baseline_tpm / matched_state_tpm); "
                    "scientific validation applies strictly to out-of-sample perturbed Data B."
                ),
                "maxCorrectionR": round(data_a_summary["maxCorrectionR"], 6),
                "originalTpmTotal": sim_summary["originalTpmTotal"],
                "originalVirtualMrnaMolecules": sim_summary["originalVirtualMrnaMolecules"],
                "correctedVirtualMrnaMolecules": sim_summary["correctedVirtualMrnaMolecules"],
                "ago2PoolCoverageSummary": simulation.get("ago2_pool_coverage_summary"),
                "matchingDiagnostics": matching_diagnostics,
                "warnings": len(warnings),
                "rawInputRetained": False,
            },
            "files": files,
            "warnings": warnings[:50],
            "topMatchedGenes": top_matched,
        }
        if in_mem_only_s1:
            out_s1["_inMemoryState"] = state_obj_s1
        return out_s1


def _compute_db_signature(db_path: Path) -> str:
    return _ec.compute_reference_db_content_hash(db_path)


def build_option_provenance(
    db_path: Path,
    results_root: Path,
    state: dict[str, Any],
    option_name: str,
    option_run_id: str,
    parameters: dict[str, Any],
    *,
    conn: sqlite3.Connection | None = None,
    db_content_hash: str | None = None,
    executed_effective_config_hash: str | None = None,
    validation_maturity_tier: str | None = None,
    overridden_config_fields: list[str] | None = None,
    write_disk: bool = True,
) -> tuple[dict[str, Any], str]:
    job_id = str(state.get("jobId") or "")
    if db_content_hash is not None:
        current_db_hash = db_content_hash
    elif conn is not None:
        _b_prov, current_db_hash = _ec._get_synchronized_db_bundle_and_hash(conn)
    else:
        current_db_hash = _ec.compute_reference_db_content_hash(db_path)
    eff_exec_hash = executed_effective_config_hash or str(
        parameters.get("effectiveModelConfigHash") or state.get("effectiveModelConfigHash") or ""
    )
    prov = {
        "optionRunId": option_run_id,
        "option": option_name,
        "createdAt": _ec.utc_now(),
        "jobId": job_id,
        "modelVersion": _ec.MODEL_VERSION,
        "baseModelVersion": state.get("modelVersion"),
        "analysisStateSchemaVersion": _ec.ANALYSIS_STATE_SCHEMA_VERSION,
        "baseAnalysisStateSchemaVersion": state.get("analysisStateSchemaVersion"),
        "codeVersion": _ec.CODE_PROVENANCE_VERSION,
        "inputSignature": str(state.get("inputSignature") or ""),
        "dbSignature": current_db_hash,
        "dbContentHash": current_db_hash,
        "baseDbContentHash": state.get("dbContentHash"),
        "executedEffectiveModelConfigHash": eff_exec_hash,
        "savedBaselineEffectiveModelConfigHash": state.get("effectiveModelConfigHash"),
        "validationMaturityTier": validation_maturity_tier or "validated_core",
        "utrUsageMode": state.get("utrUsageMode", "reference_db_default"),
        "rnaInputProvenance": state.get("rnaInputProvenance"),
        "baseParameters": {
            "tissue": state.get("tissue"),
            "tissueLabel": state.get("tissueLabel"),
            "condition": state.get("condition"),
            "conditionLabel": state.get("conditionLabel"),
            "inputType": state.get("inputType"),
            "matchingMode": state.get("matchingMode"),
            "maxMirnaMolecules": state.get("maxMirnaMolecules"),
            "maxMrnaMolecules": state.get("maxMrnaMolecules"),
            "stoichiometryRatio": state.get("stoichiometryRatio"),
            "activeMirnaFraction": state.get("activeMirnaFraction"),
            "ago2PoolMode": state.get("ago2PoolMode", DEFAULT_AGO2_POOL_MODE),
            "ago2LoadingMode": state.get("ago2LoadingMode", DEFAULT_AGO2_LOADING_MODE),
            "repressionMode": state.get("repressionMode", DEFAULT_REPRESSION_MODE),
            "rankCouplingBeta": state.get("rankCouplingBeta", DEFAULT_RANK_COUPLING_BETA),
            "randomSeed": state.get("randomSeed"),
        },
        "optionParameters": parameters,
    }
    prov_filename = f"provenance_{_ec.safe_slug(option_name)}_{option_run_id}.json"
    if write_disk:
        prov_path = results_root / job_id / prov_filename
        prov_path.parent.mkdir(parents=True, exist_ok=True)
        prov_path.write_text(json.dumps(prov, ensure_ascii=False, indent=2), encoding="utf-8")
    return prov, prov_filename

