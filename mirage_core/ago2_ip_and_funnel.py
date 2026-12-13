"""Perturbation enrichment, prediction funnel layers, denominator-preserving AGO2-IP parsers & table reclassification."""
from __future__ import annotations

import base64
from collections import Counter
import csv
import functools
import io
import math
from pathlib import Path
import re
import sqlite3
from typing import Any
from mirage_core._runtime import engine_proxy as _ec
from mirage_core.biophysics import TURNER_RT_310K_KCAL_MOL, compute_turner2004_mccaskill_ddg_open
from mirage_core.mirna_token_resolver import is_sequencing_qc_artifact_token, resolve_human_mirna_token
from mirage_core.types_and_constants import (
    AGO2_5P_NT_AFFINITY,
    DEFAULT_ACTIVE_MIRNA_FRACTION,
    DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE,
    DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
)

VALID_POST_EXPOSURE_ASSAY_TYPES: frozenset[str] = frozenset(
    {"ago2_ip_rip", "total_small_rna", "assumed_nominal"}
)


T4_LIGASE_BACKGROUND_CAPTURE_FLOOR = 0.015  # Smooth non-specific fixed-adapter T4 RNA ligase background capture floor (`P0-4`)


@functools.lru_cache(maxsize=4096)
def compute_guide_turner_single_strand_openness_thermo(seq_clean: str) -> float:
    """Exact unclipped zero-parameter Turner (2004) / McCaskill 37 C mature guide unfolded probability `P_open(s) in (0, 1]` (`P0-4`)."""
    if len(seq_clean) < 16:
        return 1.0
    ddg = compute_turner2004_mccaskill_ddg_open(seq_clean, 0, len(seq_clean))
    if ddg <= -35.0:
        return 1.0
    return min(1.0, max(1e-6, 1.0 / (1.0 + math.exp(max(-12.0, min(12.0, ddg)) / TURNER_RT_310K_KCAL_MOL))))


@functools.lru_cache(maxsize=4096)
def _cached_guide_turner_single_strand_openness(seq_clean: str) -> float:
    """Smoothly regularized fixed-adapter T4 RNA ligase capture efficiency `P_eff(s) = eps_lig + (1 - eps_lig) * P_open(s)` (`P0-4`)."""
    p_open = compute_guide_turner_single_strand_openness_thermo(seq_clean)
    return T4_LIGASE_BACKGROUND_CAPTURE_FLOOR + (1.0 - T4_LIGASE_BACKGROUND_CAPTURE_FLOOR) * p_open


def _debiased_total_small_rna_to_ago2_weights(
    conn: sqlite3.Connection,
    raw_guide_counts: dict[str, float],
) -> dict[str, float]:
    """Map post-transfection TruSeq total small-RNA counts to effective loaded AGO2 weights (`P1-5`).

    1) Corrects fixed-adapter T4 RNA ligase intramolecular hairpin exclusion via zero-parameter Turner (2004)
       single-stranded openness `C_debiased = C_raw / P_open(s_m)` (`miR-1` `P_open=0.927` vs `miR-124` `P_open=0.0135`).
    2) Applies standard MiRAGE `calibrate_mirna_weights_for_ago2` (`5'`-nt MID pocket affinity * `C_debiased^0.72`
       saturable RISC chaperone loading).
    """
    pos_keys = [k for k, v in raw_guide_counts.items() if float(v) > 0.0]
    if not pos_keys:
        return {}
    ph = ",".join("?" for _ in pos_keys)
    seq_map: dict[str, str] = {}
    for rk, rv in conn.execute(
        f"SELECT canonical_name, sequence FROM mirna_catalog WHERE canonical_name IN ({ph})",
        pos_keys,
    ):
        seq_map[str(rk)] = "".join(ch for ch in str(rv or "").upper().replace("T", "U") if ch in {"A", "U", "G", "C"})
    debiased = {
        k: float(v) / _cached_guide_turner_single_strand_openness(seq_map.get(k, ""))
        for k, v in raw_guide_counts.items()
        if float(v) > 0.0
    }
    return _ec.calibrate_mirna_weights_for_ago2(conn, debiased, "calibrated")


__all__ = [
    'VALID_POST_AGO2_IP_DENOMINATOR_SCOPES',
    'VALID_POST_EXPOSURE_ASSAY_TYPES',
    '_parse_ago2_ip_table_preserving_denominator',
    '_reclassify_and_rebuild_perturbation_tables',
    'compute_prediction_funnel_and_layers',
    'enrich_perturbation_rows_and_recommendations',
    'parse_ago2_ip_replicate_aggregation_mode',
    'parse_baseline_ago2_ip_payload',
    'parse_locus_share_param',
    'parse_post_perturbation_ago2_ip',
    'resolve_perturbation_plan_and_weights',
]

def enrich_perturbation_rows_and_recommendations(
    db_path: Path,
    data_b_rows: list[dict[str, Any]],
    *,
    baseline_tpm: dict[str, float],
    data_a: dict[str, float],
    correction_r: dict[str, float],
    matched_data_a: dict[str, int],
    direct_target_genes: set[str],
    direction_of_perturbation: str,
    tf_cascade_eta: float,
    repression_strength: float,
    tf_control_mode: str = "normal",
    repression_by_gene_mirna_a: dict[str, dict[str, float]] | None = None,
    repression_by_gene_mirna_b: dict[str, dict[str, float]] | None = None,
    bound_ago2_by_mirna_a: dict[str, dict[str, float]] | None = None,
    bound_ago2_by_mirna_b: dict[str, dict[str, float]] | None = None,
    bound_ago2_total_a: dict[str, float] | None = None,
    bound_ago2_total_b: dict[str, float] | None = None,
    counterfactual_sites_a: dict[str, list[list[Any]]] | None = None,
    counterfactual_sites_b: dict[str, list[list[Any]]] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    baseline_subpop_calibration_by_gene: dict[str, dict[str, Any]] | None = None,
    continuous_survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    site_overlap_mode: str = "competitive",
    steric_exclusion_gap_nt: int = 0,
    close_site_interaction_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    perturbed_members_set: set[str] | None = None,
    sibling_family_set: set[str] | None = None,
    candidate_meta_by_gene: dict[str, dict[str, Any]] | None = None,
    masked_tf_drivers: set[str] | None = None,
    exclude_lineage_specific_edges: bool = True,
    conn: sqlite3.Connection | None = None,
    fast_point_only: bool = False,
) -> tuple[
    list[dict[str, Any]],
    list[dict[str, Any]],
    list[dict[str, Any]],
    dict[str, float],
    dict[str, Any],
    dict[str, Any],
]:
    """Apply Stage-2 TF cascade, decompose exact counterfactual survival channels per gene, and build Validation Designer cards."""
    _ = matched_data_a
    primary_fc: dict[str, float] = {}
    for row in data_b_rows:
        g = str(row["Gene_Symbol"])
        raw_lfc = row["log2_fold_change"]
        if isinstance(raw_lfc, (int, float)) and math.isfinite(raw_lfc):
            primary_fc[g] = float(raw_lfc)
        elif raw_lfc == "inf":
            primary_fc[g] = 8.0
        elif raw_lfc == "-inf":
            primary_fc[g] = -8.0
        else:
            primary_fc[g] = 0.0

    dt_shares_main: dict[str, float] | None = (
        {
            g_dt_s: max(
                0.0,
                min(1.0, float((candidate_meta_by_gene.get(g_dt_s) or {}).get("mean_isoform_ratio", 1.0))),
            )
            for g_dt_s in direct_target_genes
        }
        if candidate_meta_by_gene
        else None
    )
    cascade_delta, active_tf_drivers, tf_diagnostics = _ec.propagate_tf_cascade(
        db_path,
        primary_fc,
        baseline_tpm,
        direct_target_genes,
        tf_cascade_eta,
        tf_control_mode=tf_control_mode,
        direct_target_shares=dt_shares_main,
        masked_tf_drivers=masked_tf_drivers,
        exclude_lineage_specific_edges=exclude_lineage_specific_edges,
        conn=conn,
    )

    # Recompute unnormalized TPM with Stage-2 transcriptional cascade if active, then normalize to TPM_TOTAL
    updated_unnorm: dict[str, float] = {}
    for row in data_b_rows:
        g = str(row["Gene_Symbol"])
        tpm_a = float(data_a.get(g, row["dataA_tpm"]))
        total_lfc = primary_fc.get(g, 0.0) + cascade_delta.get(g, 0.0)
        updated_unnorm[g] = tpm_a * math.pow(2.0, max(-15.0, min(15.0, total_lfc)))
    total_unnorm = math.fsum(updated_unnorm.values())
    norm_scale = (_ec.TPM_TOTAL / total_unnorm) if total_unnorm > 0 else 1.0

    p_set = perturbed_members_set or set()
    sib_set = (sibling_family_set or set()) - p_set
    p_or_sib_set = p_set | sib_set
    has_channel_maps = repression_by_gene_mirna_b is not None
    use_counterfactual_survival = (counterfactual_sites_a is not None) or (counterfactual_sites_b is not None)
    cf_fams_by_guide: dict[str, tuple[str, ...]] | None = None
    if use_counterfactual_survival and utr_isoform_profiles and conn is not None:
        cf_guides: set[str] = set()
        for cf_m in (counterfactual_sites_a, counterfactual_sites_b):
            if cf_m:
                for g_uk, ents_uk in cf_m.items():
                    if g_uk in utr_isoform_profiles:
                        for ent_uk in ents_uk:
                            if ent_uk:
                                cf_guides.add(str(ent_uk[0]))
        if cf_guides:
            ph_cf = ",".join("?" for _ in cf_guides)
            cf_fam_acc: dict[str, list[str]] = {}
            for r_cf in conn.execute(
                f"SELECT canonical_name, targetscan_family FROM targetscan_family_member WHERE canonical_name IN ({ph_cf}) ORDER BY canonical_name, targetscan_family",
                sorted(cf_guides),
            ):
                cf_fam_acc.setdefault(str(r_cf[0]), []).append(str(r_cf[1]))
            cf_fams_by_guide = {mk: tuple(fvs) for mk, fvs in cf_fam_acc.items()}

    enriched_rows: list[dict[str, Any]] = []
    changed_1_5x: list[dict[str, Any]] = []
    changed_2_0x: list[dict[str, Any]] = []
    data_b_map: dict[str, float] = {}
    has_cascade = bool(cascade_delta)
    min_surviving_frac = max(0.02, 1.0 - repression_strength)
    bnd_a_outer = bound_ago2_by_mirna_a or {}
    bnd_b_outer = bound_ago2_by_mirna_b or {}
    bnd_tot_a_outer = bound_ago2_total_a or {}
    bnd_tot_b_outer = bound_ago2_total_b or {}
    has_symmetric_per_mirna_bnd = bool(bnd_a_outer and bnd_b_outer) or (
        (bnd_a_outer or bnd_b_outer)
        and not (bool(bnd_tot_a_outer) and not bool(bnd_a_outer))
        and not (bool(bnd_tot_b_outer) and not bool(bnd_b_outer))
    )
    has_total_bnd = bool(bnd_tot_a_outer or bnd_tot_b_outer)
    rep_a_outer = repression_by_gene_mirna_a or {}
    rep_b_outer = repression_by_gene_mirna_b or {}
    cf_a_outer = counterfactual_sites_a or {}
    cf_b_outer = counterfactual_sites_b or {}
    utr_iso_outer = utr_isoform_profiles or {}
    bsub_outer = baseline_subpop_calibration_by_gene or {}
    cmeta_outer = candidate_meta_by_gene or {}
    human_tfs = _ec.HUMAN_TF_REGULATORS
    eval_cf_fn = _ec.evaluate_gene_counterfactual_channels

    for row in data_b_rows:
        g = str(row["Gene_Symbol"])
        p_lfc = primary_fc.get(g, 0.0)
        c_lfc = cascade_delta.get(g, 0.0) if has_cascade else 0.0

        if has_cascade:
            total_lfc = p_lfc + c_lfc
            tpm_b = updated_unnorm[g] * norm_scale
            data_b_map[g] = tpm_b
            if abs(total_lfc) <= 1e-9:
                row_dir = "unchanged"
                fold_val = 1.0
                lfc_out: float | str = 0.0
                fold_out: float | str = 1.0
            elif total_lfc > 0:
                row_dir = "up"
                fold_val = math.pow(2.0, total_lfc)
                lfc_out = round(total_lfc, 8)
                fold_out = round(fold_val, 8)
            else:
                row_dir = "down"
                fold_val = math.pow(2.0, -total_lfc)
                lfc_out = round(total_lfc, 8)
                fold_out = round(fold_val, 8)
        else:
            tpm_b = float(row["dataB_tpm"])
            data_b_map[g] = tpm_b
            row_dir = str(row["direction"])
            fold_out = row["fold_change"]
            lfc_out = row["log2_fold_change"]
            fold_val = math.inf if fold_out == "inf" else float(fold_out)
            total_lfc = p_lfc

        v_count = max(0, int(row["virtual_count"]))
        m_a = int(row["matched_molecules_dataA"])
        m_b = int(row["matched_molecules_dataB"])
        r_g = float(correction_r.get(g, 1.0))
        sat_pct = round(100.0 * m_a / v_count, 2) if v_count > 0 else 0.0
        current_surviving_frac = 1.0 / max(1.0, r_g)
        headroom_fold = max(1.0, current_surviving_frac / min_surviving_frac)

        # Physical per-gene bound AGO2 occupancy deltas (State B - State A) across the 3 guide channels (`[P0-1]`):
        # Never subtract `bnd_B - 0.0` when one side skipped `O(G x M)` per-miRNA maps (`skip_per_mirna_gene_maps=True`);
        # use exact `O(G)` scalar total bound AGO2 (`bnd_tot_b - bnd_tot_a`) so `sum(delta_bound_ago2_*) == Delta_Occ_g` identically!
        delta_bnd_pert = 0.0
        delta_bnd_sib = 0.0
        delta_bnd_other = 0.0
        if has_symmetric_per_mirna_bnd:
            bnd_a_map = bnd_a_outer.get(g)
            bnd_b_map = bnd_b_outer.get(g)
            if bnd_a_map or bnd_b_map:
                ba_d = bnd_a_map or {}
                bb_d = bnd_b_map or {}
                for m_key in (ba_d.keys() | bb_d.keys()):
                    db_m = float(bb_d.get(m_key, 0.0)) - float(ba_d.get(m_key, 0.0))
                    if abs(db_m) <= 1e-14:
                        continue
                    if m_key in p_set:
                        delta_bnd_pert += db_m
                    elif m_key in sib_set:
                        delta_bnd_sib += db_m
                    else:
                        delta_bnd_other += db_m
        elif has_total_bnd:
            tot_a_g = float(bnd_tot_a_outer.get(g, 0.0))
            tot_b_g = float(bnd_tot_b_outer.get(g, 0.0))
            tot_db_g = tot_b_g - tot_a_g
            if abs(tot_db_g) > 1e-14:
                if g not in direct_target_genes:
                    delta_bnd_other = tot_db_g
                elif bnd_b_outer and not bnd_a_outer:
                    bb_d = bnd_b_outer.get(g) or {}
                    b_pert_b = math.fsum(float(v) for mk, v in bb_d.items() if mk in p_set)
                    b_sib_b = math.fsum(float(v) for mk, v in bb_d.items() if mk in sib_set)
                    b_oth_b = max(0.0, tot_b_g - b_pert_b - b_sib_b)
                    # Partition State-A baseline total occupancy minimally using post-perturbation non-perturbed floor
                    if direction_of_perturbation == "up":
                        est_oth_a = min(tot_a_g, max(b_oth_b, tot_a_g * 0.85))
                        est_pert_a = max(0.0, tot_a_g - est_oth_a)
                    else:
                        est_oth_a = min(tot_a_g, b_oth_b)
                        est_pert_a = max(0.0, tot_a_g - est_oth_a)
                    delta_bnd_pert = b_pert_b - est_pert_a
                    delta_bnd_sib = b_sib_b
                    delta_bnd_other = tot_db_g - delta_bnd_pert - delta_bnd_sib
                else:
                    delta_bnd_pert = tot_db_g

        # Total-degradation proportional allocation (retained strictly as labeled diagnostic `delta_rep_*`)
        delta_f_pert = 0.0
        delta_f_sib = 0.0
        delta_f_other = 0.0
        pert_lfc = 0.0
        sib_lfc = 0.0
        other_lfc = 0.0
        nonlin_lfc = 0.0
        recon_err_lfc = 0.0
        rep_a_map = rep_a_outer.get(g)
        rep_b_map = rep_b_outer.get(g)
        if has_channel_maps and (rep_a_map or rep_b_map):
            denom_v = float(max(1, v_count))
            ra_d = rep_a_map or {}
            rb_d = rep_b_map or {}
            for m_key in (ra_d.keys() | rb_d.keys()):
                diff_rep = float(rb_d.get(m_key, 0.0)) - float(ra_d.get(m_key, 0.0))
                if m_key in p_set:
                    delta_f_pert += diff_rep
                elif m_key in sib_set:
                    delta_f_sib += diff_rep
                else:
                    delta_f_other += diff_rep
            delta_f_pert /= denom_v
            delta_f_sib /= denom_v
            delta_f_other /= denom_v

        tot_df_prop = delta_f_pert + delta_f_sib + delta_f_other
        prop_other_lfc = (p_lfc * (delta_f_other / tot_df_prop)) if abs(tot_df_prop) > 1e-13 else 0.0
        if abs(prop_other_lfc) <= 1e-13:
            prop_other_lfc = 0.0

        is_direct = g in direct_target_genes
        if use_counterfactual_survival:
            cf_a_g_cur = cf_a_outer.get(g)
            cf_b_g_cur = cf_b_outer.get(g)
            if (fast_point_only and not is_direct) or (
                not is_direct
                and not any(ent[0] in p_or_sib_set for ent in (cf_a_g_cur or ()))
                and not any(ent[0] in p_or_sib_set for ent in (cf_b_g_cur or ()))
            ):
                pert_lfc, sib_lfc, other_lfc, nonlin_lfc, recon_err_lfc = 0.0, 0.0, p_lfc, 0.0, 0.0
            else:
                pert_lfc, sib_lfc, other_lfc, nonlin_lfc, recon_err_lfc = eval_cf_fn(
                    cf_a_g_cur,
                    cf_b_g_cur,
                    p_lfc,
                    p_set,
                    sib_set,
                    utr_isoform_profiles_gene=utr_iso_outer.get(g),
                    mirna_families_by_guide=cf_fams_by_guide,
                    baseline_subpop_calibration_gene=bsub_outer.get(g),
                    survival_formula=continuous_survival_formula,
                    overlap_mode=site_overlap_mode,
                    steric_gap_nt=steric_exclusion_gap_nt,
                    close_site_mode=close_site_interaction_mode,
                    return_recon_error=True,
                    fast_point_only=fast_point_only,
                )
        elif has_channel_maps and (v_count > 0 or rep_a_map or rep_b_map):
            # Discrete 1:1 additive molecule repression (`eff_rep_sum = sum_m rep_m` is linear in per-guide repression!)
            denom_v = float(max(1, v_count))
            s_a_disc = max(0.01, 1.0 - min(0.99, (math.fsum(rep_a_map.values()) if rep_a_map else 0.0) / denom_v))
            s_baa_disc = max(0.01, min(1.0, s_a_disc - delta_f_pert))
            s_aba_disc = max(0.01, min(1.0, s_a_disc - delta_f_sib))
            s_aab_disc = max(0.01, min(1.0, s_a_disc - delta_f_other))
            pert_lfc = 0.0 if abs(delta_f_pert) <= 1e-14 else math.log2(s_baa_disc / s_a_disc)
            sib_lfc = 0.0 if abs(delta_f_sib) <= 1e-14 else math.log2(s_aba_disc / s_a_disc)
            other_lfc = 0.0 if abs(delta_f_other) <= 1e-14 else math.log2(s_aab_disc / s_a_disc)
            nonlin_lfc = p_lfc - (pert_lfc + sib_lfc + other_lfc)
            if abs(nonlin_lfc) <= 1e-13:
                nonlin_lfc = 0.0
        elif is_direct:
            pert_lfc = p_lfc
        else:
            other_lfc = p_lfc

        role = "TF_Regulator" if g in human_tfs else "Effector"
        if row_dir == "unchanged":
            mech = "unchanged"
        elif abs(c_lfc) > abs(p_lfc) and abs(c_lfc) >= 0.02:
            mech = "secondary_tf_cascade"
        elif use_counterfactual_survival or has_channel_maps:
            if row_dir == "down":
                if is_direct and pert_lfc < -1e-6 and abs(pert_lfc) >= abs(sib_lfc + other_lfc) - 1e-9:
                    mech = (
                        "competitive_steric_site_unmasking"
                        if direction_of_perturbation == "down"
                        else "direct_ago2_repression"
                    )
                elif sib_lfc < -1e-6 and abs(sib_lfc) >= abs(other_lfc) - 1e-9:
                    mech = "sibling_family_compensation"
                elif (sib_lfc + other_lfc) < -1e-6:
                    mech = "freed_ago2_redistribution"
                elif abs(c_lfc) > 0:
                    mech = "secondary_tf_cascade"
                else:
                    mech = (
                        ("competitive_steric_site_unmasking" if direction_of_perturbation == "down" else "direct_ago2_repression")
                        if (is_direct and pert_lfc < -1e-9)
                        else "freed_ago2_redistribution"
                    )
            else:
                if is_direct and direction_of_perturbation == "up" and (pert_lfc > 1e-6 or (sib_lfc + other_lfc + nonlin_lfc) > 1e-6):
                    mech = "competitive_steric_site_displacement"
                elif is_direct and pert_lfc > 1e-6 and abs(pert_lfc) >= abs(sib_lfc + other_lfc) - 1e-9:
                    mech = "direct_ago2_derepression"
                elif (sib_lfc + other_lfc) > 1e-6:
                    mech = "ago2_competition_derepression"
                elif abs(c_lfc) > 0:
                    mech = "secondary_tf_cascade"
                else:
                    mech = "direct_ago2_derepression" if (is_direct and pert_lfc > 1e-9) else "ago2_competition_derepression"
        elif is_direct and row_dir == "down" and direction_of_perturbation == "up":
            mech = "direct_ago2_repression"
        elif is_direct and row_dir == "up" and direction_of_perturbation == "down":
            mech = "direct_ago2_derepression"
        elif row_dir == "up" and m_b < m_a:
            mech = "ago2_competition_derepression"
        elif row_dir == "down" and m_b > m_a:
            mech = "freed_ago2_redistribution"
        elif abs(c_lfc) > 0:
            mech = "secondary_tf_cascade"
        else:
            mech = "direct_ago2_repression" if (is_direct and row_dir == "down") else "ago2_competition_derepression"

        tpm_a_row = float(data_a.get(g, row["dataA_tpm"]))
        if tpm_a_row == 0 and tpm_b == 0:
            comp_lfc_out: float | str = 0.0
        elif tpm_a_row <= 0:
            comp_lfc_out = "inf"
        elif tpm_b <= 0:
            comp_lfc_out = "-inf"
        else:
            comp_lfc_out = round(math.log2(tpm_b / tpm_a_row), 8)
        eff_gamma = norm_scale if has_cascade else float(row.get("compositional_closure_gamma", 1.0))

        if row_dir == "unchanged":
            resp_layer = "unchanged"
            if tpm_a_row <= 0.0:
                zero_reason = "input_unmeasured_or_zero_baseline"
            elif (not is_direct) and not rep_a_map and not rep_b_map:
                zero_reason = "no_conserved_or_registered_site"
            else:
                zero_reason = "computed_zero_net_shift"
        elif abs(c_lfc) > 1e-9 and (not is_direct or abs(c_lfc) > abs(p_lfc)):
            resp_layer = "secondary_tf_cascade_hypothesis"
            zero_reason = "nonzero_predicted_shift"
        elif is_direct:
            resp_layer = "direct_mre_primary"
            zero_reason = "nonzero_predicted_shift"
        else:
            resp_layer = "indirect_ago2_competition"
            zero_reason = "nonzero_predicted_shift"

        cmeta = (candidate_meta_by_gene or {}).get(g, {})
        updated_row = dict(row)
        updated_row["dataB_tpm"] = round(tpm_b, 8)
        updated_row["direction"] = row_dir
        updated_row["fold_change"] = fold_out
        updated_row["log2_fold_change"] = lfc_out
        updated_row["compositional_tpm_log2fc"] = comp_lfc_out
        updated_row["compositional_closure_gamma"] = round(eff_gamma, 10)
        updated_row["mechanism_class"] = mech
        updated_row["response_layer"] = resp_layer
        updated_row["zero_effect_reason"] = zero_reason
        updated_row["gene_role"] = role
        updated_row["baseline_saturation_pct"] = sat_pct
        updated_row["repression_headroom_fold"] = round(headroom_fold, 4)
        updated_row["primary_ago2_log2fc"] = round(p_lfc, 8)
        updated_row["perturbed_mirna_log2fc"] = round(pert_lfc, 8)
        updated_row["endogenous_displacement_log2fc"] = round(sib_lfc + other_lfc, 8)
        updated_row["sibling_family_log2fc"] = round(sib_lfc, 8)
        updated_row["other_mirnas_log2fc"] = round(other_lfc, 8)
        updated_row["nonlinear_interaction_log2fc"] = round(nonlin_lfc, 8)
        updated_row["attribution_reconstruction_error_log2fc"] = round(recon_err_lfc, 8)
        updated_row["proportional_allocation_other_log2fc"] = round(prop_other_lfc, 8)
        updated_row["tf_cascade_log2fc"] = round(c_lfc, 8)
        updated_row["delta_bound_ago2_perturbed"] = round(delta_bnd_pert, 8)
        updated_row["delta_bound_ago2_sibling"] = round(delta_bnd_sib, 8)
        updated_row["delta_bound_ago2_other"] = round(delta_bnd_other, 8)
        updated_row["delta_rep_perturbed_mirna"] = round(delta_f_pert, 6)
        updated_row["delta_rep_sibling_family"] = round(delta_f_sib, 6)
        updated_row["delta_rep_other_mirnas"] = round(delta_f_other, 6)
        updated_row["representative_transcript_id"] = str(cmeta.get("representative_transcript_id") or "")
        updated_row["target_site_types"] = str(cmeta.get("site_type_summary") or "")
        enriched_rows.append(updated_row)

        if fold_val >= 1.5 - 1e-12 and row_dir != "unchanged":
            c_entry = {
                "Gene_Symbol": g,
                "dataA_tpm": updated_row["dataA_tpm"],
                "dataB_tpm": updated_row["dataB_tpm"],
                "direction": row_dir,
                "fold_change": fold_out,
                "log2_fold_change": lfc_out,
                "compositional_tpm_log2fc": comp_lfc_out,
                "mechanism_class": mech,
                "zero_effect_reason": updated_row["zero_effect_reason"],
                "gene_role": role,
                "baseline_saturation_pct": sat_pct,
                "repression_headroom_fold": updated_row["repression_headroom_fold"],
                "primary_ago2_log2fc": updated_row["primary_ago2_log2fc"],
                "perturbed_mirna_log2fc": updated_row["perturbed_mirna_log2fc"],
                "endogenous_displacement_log2fc": updated_row["endogenous_displacement_log2fc"],
                "sibling_family_log2fc": updated_row["sibling_family_log2fc"],
                "other_mirnas_log2fc": updated_row["other_mirnas_log2fc"],
                "nonlinear_interaction_log2fc": updated_row["nonlinear_interaction_log2fc"],
                "attribution_reconstruction_error_log2fc": updated_row["attribution_reconstruction_error_log2fc"],
                "proportional_allocation_other_log2fc": updated_row["proportional_allocation_other_log2fc"],
                "tf_cascade_log2fc": updated_row["tf_cascade_log2fc"],
                "delta_bound_ago2_perturbed": updated_row["delta_bound_ago2_perturbed"],
                "delta_bound_ago2_sibling": updated_row["delta_bound_ago2_sibling"],
                "delta_bound_ago2_other": updated_row["delta_bound_ago2_other"],
                "delta_rep_perturbed_mirna": updated_row["delta_rep_perturbed_mirna"],
                "delta_rep_sibling_family": updated_row["delta_rep_sibling_family"],
                "delta_rep_other_mirnas": updated_row["delta_rep_other_mirnas"],
                "representative_transcript_id": updated_row["representative_transcript_id"],
                "target_site_types": updated_row["target_site_types"],
                "correction_R": updated_row["correction_R"],
                "matched_molecules_dataA": m_a,
                "matched_molecules_dataB": m_b,
                "virtual_count": v_count,
            }
            changed_1_5x.append(c_entry)
            if fold_val >= 2.0 - 1e-12:
                changed_2_0x.append(dict(c_entry))

    sort_key = lambda item: (
        -(round(float(item["fold_change"]), 6) if item["fold_change"] != "inf" else math.inf),
        -abs(int(item["matched_molecules_dataB"]) - int(item["matched_molecules_dataA"])),
        -max(float(item["dataA_tpm"]), float(item["dataB_tpm"])),
        str(item["Gene_Symbol"]),
    )
    changed_1_5x.sort(key=sort_key)
    changed_2_0x.sort(key=sort_key)

    expected_primary_mech = (
        "direct_ago2_repression" if direction_of_perturbation == "up" else "direct_ago2_derepression"
    )
    reporter_cands = [
        r
        for r in enriched_rows
        if r["mechanism_class"] == expected_primary_mech
        and float(r["dataA_tpm"]) >= 10.0
        and r["fold_change"] != "inf"
        and float(r["fold_change"]) >= 1.25
    ]
    reporter_cands.sort(key=lambda r: (-float(r["fold_change"]), -float(r["dataA_tpm"]), str(r["Gene_Symbol"])))

    driver_cands = [
        r
        for r in enriched_rows
        if r["gene_role"] == "TF_Regulator"
        and r["direction"] != "unchanged"
        and r["fold_change"] != "inf"
        and float(r["fold_change"]) >= 1.15
    ]
    driver_cands.sort(
        key=lambda r: (
            0 if str(r["Gene_Symbol"]) in direct_target_genes else 1,
            -float(r["fold_change"]),
            str(r["Gene_Symbol"]),
        )
    )

    saturated_cautions = [
        r
        for r in enriched_rows
        if str(r["Gene_Symbol"]) in direct_target_genes
        and (float(r["baseline_saturation_pct"]) >= 45.0 or float(r["correction_R"]) >= 1.75)
        and float(r["dataA_tpm"]) >= 5.0
    ]
    saturated_cautions.sort(key=lambda r: (-float(r["correction_R"]), -float(r["baseline_saturation_pct"])))

    comp_monitors = [
        r
        for r in enriched_rows
        if r["mechanism_class"] in {"ago2_competition_derepression", "freed_ago2_redistribution", "sibling_family_compensation"}
        and float(r["dataA_tpm"]) >= 10.0
        and r["fold_change"] != "inf"
        and float(r["fold_change"]) >= 1.25
    ]
    comp_monitors.sort(key=lambda r: (-float(r["fold_change"]), -float(r["dataA_tpm"])))

    def _compact_card(r: dict[str, Any], note: str) -> dict[str, Any]:
        return {
            "Gene_Symbol": r["Gene_Symbol"],
            "direction": r["direction"],
            "fold_change": r["fold_change"],
            "dataA_tpm": round(float(r["dataA_tpm"]), 2),
            "correction_R": round(float(r["correction_R"]), 3),
            "baseline_saturation_pct": r["baseline_saturation_pct"],
            "repression_headroom_fold": r["repression_headroom_fold"],
            "perturbed_mirna_log2fc": r["perturbed_mirna_log2fc"],
            "sibling_family_log2fc": r["sibling_family_log2fc"],
            "other_mirnas_log2fc": r["other_mirnas_log2fc"],
            "nonlinear_interaction_log2fc": r.get("nonlinear_interaction_log2fc", 0.0),
            "tf_cascade_log2fc": r["tf_cascade_log2fc"],
            "delta_bound_ago2_perturbed": r.get("delta_bound_ago2_perturbed", 0.0),
            "delta_bound_ago2_other": r.get("delta_bound_ago2_other", 0.0),
            "representative_transcript_id": r["representative_transcript_id"],
            "target_site_types": r["target_site_types"],
            "mechanism_class": r["mechanism_class"],
            "gene_role": r["gene_role"],
            "assayNote": note,
        }

    recommendations = {
        "reporterPositiveControls": [
            _compact_card(
                r,
                "3'UTR野生型/シード変異ルシフェラーゼ・AGO2-RIP推奨コントロール（操作miRNA自身の結合増減が支配的）",
            )
            for r in reporter_cands[:4]
        ],
        "phenotypeDriverCandidates": [
            _compact_card(
                r,
                "表現型ドライバー候補（転写因子・マスター制御因子；摂動RNA-seq/RT-qPCR＋機能レスキュー向け）",
            )
            for r in driver_cands[:5]
        ],
        "saturatedCautionTargets": [
            _compact_card(
                r,
                f"Control時点で既に高飽和 (R={float(r['correction_R']):.2f}x, 占有{r['baseline_saturation_pct']}%) — Mimic追加よりLNA阻害/KOで大変動",
            )
            for r in saturated_cautions[:4]
        ],
        "competitionOffTargetMonitors": [
            _compact_card(
                r,
                "Ago2競合/再配分モニター遺伝子（摂動RNA-seq/RT-qPCRで非標的RISCシフトを監視）",
            )
            for r in comp_monitors[:4]
        ],
        "activeTfDrivers": active_tf_drivers,
        "validationAssayGuidance": {
            "directBindingProof": "AGO2-CLIP / RIP-qPCR or WT vs seed-mutant 3'UTR luciferase reporter (verifies physical MRE causality)",
            "steadyStateAbundanceProof": "Perturbation RNA-seq or RT-qPCR / Western blot (measures net primary + competition + TF steady-state shift)",
        },
    }
    return enriched_rows, changed_1_5x, changed_2_0x, data_b_map, recommendations, tf_diagnostics


def compute_prediction_funnel_and_layers(
    data_b_rows: list[dict[str, Any]],
    *,
    direct_target_genes: set[str],
    repression_data_a: dict[str, float],
    repression_data_b: dict[str, float],
    bound_ago2_data_a: dict[str, float] | None = None,
    bound_ago2_data_b: dict[str, float] | None = None,
    bound_ago2_by_mirna_a: dict[str, dict[str, float]] | None = None,
    bound_ago2_by_mirna_b: dict[str, dict[str, float]] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Track the 4-stage zero-prediction diagnostic funnel and separate direct MRE vs secondary TF cascade layers.

    Stages for reference-DB candidate direct targets of the perturbed miRNA(s):
      Stage 1: Candidate MRE registered in reference DB (and retained by 3'UTR availability)
      Stage 2: Assigned baseline virtual mRNA molecules (or positive continuous baseline mRNA units)
      Stage 3: Pre-rounding per-guide / total bound AGO2 occupancy shifted between Data A and Data B
      Stage 4: Non-zero final predicted log2_fold_change emitted
    """
    s1_db_cands = 0
    s2_virtual_mrna = 0
    s3_occ_changed = 0
    s4_nonzero_lfc = 0
    drop_s2 = 0
    drop_s3 = 0
    drop_s4 = 0
    indirect_nonzero = 0
    total_expressed = 0
    total_nonzero_all = 0

    direct_primary_lfcs: list[float] = []
    direct_c15_primary_only = 0
    indirect_ago2_nonzero = 0
    indirect_ago2_c15 = 0
    tf_nonzero_delta = 0
    tf_pure_secondary = 0
    c15_with_cascade = 0
    c15_without_cascade = 0

    for row in data_b_rows:
        g = str(row["Gene_Symbol"])
        tpm_a = float(row.get("dataA_tpm", 0.0))
        vc = int(row.get("virtual_count", 0))
        if tpm_a > 0.0:
            total_expressed += 1
        m_a = int(row.get("matched_molecules_dataA", 0))
        m_b = int(row.get("matched_molecules_dataB", 0))
        rep_a = float(repression_data_a.get(g, 0.0))
        rep_b = float(repression_data_b.get(g, 0.0))
        if bound_ago2_data_a is not None and bound_ago2_data_b is not None:
            occ_a = float(bound_ago2_data_a.get(g, 0.0))
            occ_b = float(bound_ago2_data_b.get(g, 0.0))
            by_m_a = (bound_ago2_by_mirna_a or {}).get(g) or {}
            by_m_b = (bound_ago2_by_mirna_b or {}).get(g) or {}
            guide_occ_shifted = any(
                abs(float(by_m_b.get(mk, 0.0)) - float(by_m_a.get(mk, 0.0))) > 1e-12
                for mk in (set(by_m_a) | set(by_m_b))
            )
            occ_changed = (abs(occ_b - occ_a) > 1e-12) or guide_occ_shifted
        else:
            occ_a = m_a / float(max(1, vc)) if vc > 0 else 0.0
            occ_b = m_b / float(max(1, vc)) if vc > 0 else 0.0
            occ_changed = m_a != m_b
        row["bound_ago2_dataA"] = round(occ_a, 8)
        row["bound_ago2_dataB"] = round(occ_b, 8)

        raw_lfc = row.get("log2_fold_change", 0.0)
        lfc_val = float(raw_lfc) if isinstance(raw_lfc, (int, float)) and math.isfinite(float(raw_lfc)) else 0.0
        p_lfc = float(row.get("primary_ago2_log2fc", 0.0))
        c_lfc = float(row.get("tf_cascade_log2fc", 0.0))
        is_nonzero = str(row.get("direction", "unchanged")) != "unchanged" and (
            abs(lfc_val) > 1e-11 or raw_lfc in {"inf", "-inf"}
        )
        if is_nonzero:
            total_nonzero_all += 1

        if abs(lfc_val) >= math.log2(1.5) - 1e-9:
            c15_with_cascade += 1
        if abs(p_lfc) >= math.log2(1.5) - 1e-9:
            c15_without_cascade += 1
        if abs(c_lfc) > 1e-9:
            tf_nonzero_delta += 1

        if g in direct_target_genes:
            s1_db_cands += 1
            direct_primary_lfcs.append(p_lfc)
            if abs(p_lfc) >= math.log2(1.5) - 1e-9:
                direct_c15_primary_only += 1
            # In continuous mode, positive tpm_a carries continuous molecule units even when vc == 0
            has_baseline_units = (vc > 0) or (tpm_a > 0.0 and (occ_a > 0.0 or occ_b > 0.0 or rep_a > 0.0 or rep_b > 0.0))
            if not has_baseline_units:
                drop_s2 += 1
                row["prediction_funnel_stage"] = "dropout_stage2_zero_virtual_mrna"
            else:
                s2_virtual_mrna += 1
                if not occ_changed:
                    drop_s3 += 1
                    row["prediction_funnel_stage"] = "dropout_stage3_unchanged_ago2_occupancy"
                else:
                    s3_occ_changed += 1
                    if not is_nonzero:
                        drop_s4 += 1
                        row["prediction_funnel_stage"] = "dropout_stage4_zero_final_log2fc"
                    else:
                        s4_nonzero_lfc += 1
                        row["prediction_funnel_stage"] = "stage4_nonzero_predicted_log2fc"
        else:
            if abs(p_lfc) > 1e-9:
                indirect_ago2_nonzero += 1
                if abs(p_lfc) >= math.log2(1.5) - 1e-9:
                    indirect_ago2_c15 += 1
            if abs(p_lfc) <= 1e-9 and abs(c_lfc) > 1e-9 and is_nonzero:
                tf_pure_secondary += 1
            if is_nonzero:
                indirect_nonzero += 1
                row["prediction_funnel_stage"] = "indirect_nonzero_predicted_log2fc"
            else:
                row["prediction_funnel_stage"] = "non_candidate_unchanged"

    zero_reason_counts = Counter(
        str(r.get("zero_effect_reason") or "nonzero_predicted_shift")
        for r in data_b_rows
        if str(r.get("zero_effect_reason") or "nonzero_predicted_shift") != "nonzero_predicted_shift"
    )
    expressed_gene_set_b = {str(r["Gene_Symbol"]) for r in data_b_rows if float(r.get("dataA_tpm", 0.0)) > 0.0}
    zero_row_gene_set_b = {str(r["Gene_Symbol"]) for r in data_b_rows if float(r.get("dataA_tpm", 0.0)) <= 0.0}
    unmeasured_direct_cnt = len(direct_target_genes - expressed_gene_set_b - zero_row_gene_set_b)
    tot_unmeasured_or_zero_base = int(zero_reason_counts.get("input_unmeasured_or_zero_baseline", 0)) + unmeasured_direct_cnt
    funnel = {
        "totalExpressedGenes": total_expressed,
        "totalNonzeroPredictedGenes": total_nonzero_all,
        "stage1DbCandidateGenes": s1_db_cands,
        "stage2AssignedVirtualMrna": s2_virtual_mrna,
        "stage3ChangedAgo2Occupancy": s3_occ_changed,
        "stage3MeasurementBasis": "pre_rounding_per_guide_bound_ago2",
        "stage4NonzeroPredictedLog2fc": s4_nonzero_lfc,
        "dropoutStage2ZeroVirtualMrna": drop_s2,
        "dropoutStage3UnchangedAgo2Occupancy": drop_s3,
        "dropoutStage4ZeroFinalLog2fc": drop_s4,
        "indirectNonCandidateChangedGenes": indirect_nonzero,
        "directCandidateNonzeroRate": round(s4_nonzero_lfc / max(1, s1_db_cands), 4) if s1_db_cands > 0 else 0.0,
        "zeroEffectBreakdown": {
            "noConservedOrRegisteredSite": int(zero_reason_counts.get("no_conserved_or_registered_site", 0)),
            "inputUnmeasuredOrZeroBaseline": tot_unmeasured_or_zero_base,
            "computedZeroNetShift": int(zero_reason_counts.get("computed_zero_net_shift", 0)),
            "noConservedOrRegisteredSiteGenes": int(zero_reason_counts.get("no_conserved_or_registered_site", 0)),
            "inputUnmeasuredOrZeroBaselineGenes": tot_unmeasured_or_zero_base,
            "computedZeroNetShiftGenes": int(zero_reason_counts.get("computed_zero_net_shift", 0)),
        },
    }
    med_dir_primary = round(_ec._median_float(direct_primary_lfcs), 6) if direct_primary_lfcs else 0.0
    layer_summary = {
        "directTargetLayer": {
            "candidateGeneCount": s1_db_cands,
            "nonzeroPrimaryAgo2Count": sum(1 for x in direct_primary_lfcs if abs(x) > 1e-9),
            "changed1_5xPrimaryAgo2Only": direct_c15_primary_only,
            "medianPrimaryAgo2Log2FC": med_dir_primary,
        },
        "indirectAgo2CompetitionLayer": {
            "nonzeroPrimaryAgo2Count": indirect_ago2_nonzero,
            "changed1_5xPrimaryAgo2Only": indirect_ago2_c15,
        },
        "secondaryTfCascadeHypothesisLayer": {
            "layerStatus": "exploratory_hypothesis_generation",
            "tfCascadeActive": tf_nonzero_delta > 0,
            "genesWithCascadeDelta": tf_nonzero_delta,
            "purelySecondaryTfShiftedGenes": tf_pure_secondary,
            "totalChanged1_5xWithoutCascade": c15_without_cascade,
            "totalChanged1_5xWithCascade": c15_with_cascade,
        },
    }
    return funnel, layer_summary


def parse_locus_share_param(raw_locus_share: Any) -> float | None:
    if raw_locus_share is None or str(raw_locus_share).strip() == "":
        return None
    parsed = float(raw_locus_share)
    if not math.isfinite(parsed) or not (0.0 < parsed <= 1.0):
        raise ValueError("locusShare must be a number in (0.0, 1.0].")
    return parsed


def resolve_perturbation_plan_and_weights(
    conn: sqlite3.Connection,
    *,
    raw_mirna: str,
    preset: dict[str, Any],
    perturb_family: bool,
    raw_locus_id: str | None,
    parsed_locus_share: float | None,
    base_weights: dict[str, float],
    raw_base_weights: dict[str, float],
    ago2_loading_mode: str,
    locus_share_mode: str = "auto",
    sister_arm_replicate_counts: Any = None,
    perturbation_stage_override: str | None = None,
) -> dict[str, Any]:
    """Shared 3-stage perturbation target, locus-retention, AGO2 loading, and target-accessibility resolver.

    Separates three physical intervention stages:
      1. `total_mature_mirna`: scales raw mature miRNA abundance `R_m` symmetrically (both up and down) BEFORE applying
         the identical coordinate-wise AGO2 loading calibration `W_m = lambda_5p(m) * R_m^gamma` (`up_10x -> 10^0.72`, `down_0_1x -> 0.1^0.72`).
      2. `ago2_loaded_guide`: sets/scales AGO2-loaded guide abundance directly (`mimic_*pct`, `lentiviral_oe`, `antagomir_degradation`),
         competing for or releasing cellular AGO2 loading capacity.
      3. `target_accessible_guide`: sterically sequesters already-loaded AGO2-guide complexes (`lna_antagomir`, `tough_decoy`,
         Hogan et al. NAR 2014) via `target_accessible_fractions` while keeping AGO2 loading weights `variant_weights == base_weights` intact.
    """
    preset_mode = str(preset.get("mode") or "fold")
    default_stage = str(preset.get("stage") or "total_mature_mirna")
    if perturbation_stage_override is not None and str(perturbation_stage_override).strip():
        perturbation_stage = str(perturbation_stage_override).strip().lower()
        if perturbation_stage not in _ec.VALID_PERTURBATION_STAGES:
            raise ValueError(f"perturbationStage must be one of {sorted(_ec.VALID_PERTURBATION_STAGES)}.")
    else:
        perturbation_stage = default_stage
    multiplier = float(preset["multiplier"]) if preset.get("multiplier") is not None else None
    occupancy = float(preset["occupancy"]) if preset.get("occupancy") is not None else None
    direction = str(preset["direction"])

    extra_warnings: list[str] = []
    cluster_id: str | None = None
    cluster_label: str | None = None
    paralog_diagnostics: dict[str, Any] | None = None
    deleted_loci_info: list[dict[str, Any]] = []
    per_arm_retention: dict[str, float] | None = None
    locus_diagnostics: dict[str, Any] | None = None
    target_accessible_fractions: dict[str, float] | None = None

    canonical = _ec.canonical_from_payload(conn, raw_mirna)
    families, family_members = _ec.seed_family_members_for_mirna(conn, canonical)
    eff_perturb_family = bool(perturb_family)

    if preset_mode == "no_change":
        perturbed_members = family_members if eff_perturb_family else [canonical]
        return {
            "canonical": canonical,
            "families": families,
            "family_members": family_members,
            "perturb_family": eff_perturb_family,
            "perturbed_members": perturbed_members,
            "perturbation_stage": "total_mature_mirna",
            "target_accessible_fractions": None,
            "per_arm_retention": None,
            "deleted_loci_info": [],
            "locus_diagnostics": None,
            "cluster_id": None,
            "cluster_label": None,
            "paralog_diagnostics": None,
            "variant_weights": dict(base_weights),
            "warnings": [],
        }

    if preset_mode in {"family_fold", "family_loaded_fold", "family_accessible_fold"}:
        eff_perturb_family = True
        perturbed_members = list(family_members) if family_members else [canonical]
    elif preset_mode in {"crispr_ko", "crispr_all_loci_ko"}:
        all_loci_flag = preset_mode == "crispr_all_loci_ko"
        if eff_perturb_family:
            expanded_ret: dict[str, float] = {}
            for m in family_members:
                ret_m, del_m, _all_m, _cnt_m, _amb_m = _ec.compute_locus_ko_retention_factors(
                    conn, m, all_loci=True
                )
                expanded_ret.update(ret_m)
                deleted_loci_info.extend(del_m)
            per_arm_retention = expanded_ret
            perturbed_members = sorted(expanded_ret.keys())
        else:
            ret_map, del_loci, all_loci, arm_counts, amb_used, locus_diag = _ec.compute_locus_ko_retention_and_diagnostics(
                conn,
                canonical,
                all_loci=all_loci_flag,
                locus_id=raw_locus_id,
                locus_share=parsed_locus_share,
                raw_base_weights=raw_base_weights,
                locus_share_mode=locus_share_mode,
                sister_arm_replicate_counts=sister_arm_replicate_counts,
            )
            locus_diagnostics = locus_diag
            per_arm_retention = ret_map
            deleted_loci_info = del_loci
            perturbed_members = sorted(ret_map.keys())
            del_names = ", ".join(
                f"{loc['locusId']}{(' (' + loc['cytoband'] + ')') if loc.get('cytoband') else ''}"
                for loc in del_loci
            )
            intact_loci = [
                loc for loc in all_loci if loc["locusId"] not in {d["locusId"] for d in del_loci}
            ]
            partial_arms = [
                f"{arm} (残存{ret_map[arm] * 100:.0f}% / 全{arm_counts.get(arm, 1)}遺伝子座)"
                for arm in perturbed_members
                if 0.0 < ret_map[arm] < 1.0
            ]
            zero_co_arms = [
                arm for arm in perturbed_members if arm != canonical and ret_map[arm] == 0.0
            ]
            if amb_used:
                all_loc_names = ", ".join(str(loc["locusId"]) for loc in all_loci)
                extra_warnings.append(
                    f"重複遺伝子座の明示注意: {canonical} は複数の前駆体遺伝子座 ({all_loc_names}) から転写される共有成熟鎖です。"
                    f"単一ローカスKOとして {del_names} を欠失対象としました（別ローカス指定は locusId、全重複ローカス一括欠失は crispr_all_loci_ko を選択）。"
                )
            if partial_arms:
                intact_names = ", ".join(str(loc["locusId"]) for loc in intact_loci)
                basis_str = str(locus_diag.get("locusShareBasis") or "")
                basis_note = (
                    "（反対側固有鎖の基準発現比からローカス寄与率を推定し、不確実性範囲を併記）"
                    if basis_str == "sister_arm_empirical_proxy"
                    else (
                        "（指定されたローカス寄与率 locusShare を適用）"
                        if basis_str == "user_specified"
                        else "（成熟small RNA-seq単独では重複ローカス間の転写寄与比は識別不能なため、寄与率変動時の予測範囲を併記）"
                    )
                )
                extra_warnings.append(
                    f"単一遺伝子座 CRISPR KO ({del_names}): 別遺伝子座 ({intact_names}) の固有産物は無傷のまま維持し、"
                    f"複数ローカス共有成熟鎖 {', '.join(partial_arms)} にローカス残存比を適用しました{basis_note}。"
                )
            elif zero_co_arms:
                extra_warnings.append(
                    f"CRISPR前駆体ヘアピンKO ({del_names}): 同一遺伝子座の相方鎖 ({', '.join(zero_co_arms)}) も同時に消失(×0)としてシミュレートしました。"
                )
    elif preset_mode == "cluster_fold":
        cluster_id, cluster_label, perturbed_members, cluster_ret = _ec.cluster_members_for_mirna(conn, canonical)
        per_arm_retention = cluster_ret
        if cluster_label:
            partial_c = [f"{a} (残存{r * 100:.0f}%)" for a, r in cluster_ret.items() if 0.0 < r < 1.0]
            partial_note = f"（別染色体と共有される成熟鎖 {', '.join(partial_c)} は当該クラスター寄与分のみ減算）" if partial_c else ""
            extra_warnings.append(
                f"ポリシストロニック・クラスターKO ({cluster_label}): 当該染色体ローカス由来の計{len(perturbed_members)}成熟鎖を変動しました{partial_note}。"
            )
        else:
            extra_warnings.append(
                f"{canonical} は登録クラスター外のため、同一前駆体ローカス ({', '.join(perturbed_members)}) を対象としました。"
            )
    elif preset_mode == "cluster_occupancy":
        cluster_id, cluster_label, perturbed_members, _cluster_ret = _ec.cluster_members_for_mirna(conn, canonical)
        if cluster_label:
            extra_warnings.append(
                f"ポリシストロニック・クラスター共発現 ({cluster_label}): 計{len(perturbed_members)}成熟鎖にモデル重みシェアを配分しました。"
            )
        else:
            extra_warnings.append(
                f"{canonical} は登録クラスター外のため、同一前駆体ローカス ({', '.join(perturbed_members)}) を対象としました。"
            )
    elif preset_mode == "lentiviral_occupancy":
        perturbed_members = family_members if eff_perturb_family else _ec.stem_sister_arms_for_mirna(conn, canonical)
    else:
        perturbed_members = family_members if eff_perturb_family else [canonical]

    if eff_perturb_family and not families:
        extra_warnings.append(
            f"{canonical} has no registered TargetScan seed family; only {canonical} was perturbed."
        )

    # Strict Control-Perturbation Invariance: start from base_weights and modify ONLY perturbed species
    variant_weights = dict(base_weights)

    if preset_mode in {"mimic_occupancy", "lentiviral_occupancy", "cluster_occupancy"}:
        assert occupancy is not None and 0.0 < occupancy < 1.0
        perturbation_stage = "ago2_loaded_guide"
        variant_weights, fallback_used = _ec.build_exogenous_pool_share_weights(
            base_weights,
            perturbed_members,
            canonical,
            occupancy,
        )
        if fallback_used and eff_perturb_family and families:
            extra_warnings.append(
                f"All members of seed family ({', '.join(families)}) were absent in the input profile; "
                f"specified exogenous pool weight share ({occupancy * 100:.0f}%) was assigned to {canonical}."
            )
    elif perturbation_stage == "target_accessible_guide" and direction == "down":
        # Stage 3 (Steric duplex-blocking / decoy sequestration of already-loaded AGO2-guide):
        # Loading weights `variant_weights` remain 100% identical to `base_weights` (zero artificial AGO2 slot freeing!),
        # while target-accessible fraction is scaled by `factor`.
        expressed_members = [m for m in perturbed_members if base_weights.get(m, 0.0) > 0.0]
        if not expressed_members:
            extra_warnings.append(
                f"All perturbed miRNAs ({', '.join(perturbed_members[:4])}) had zero expression in the input profile; "
                "steric target-accessibility inhibition keeps their accessible AGO2 at 0."
            )
        else:
            target_accessible_fractions = {}
            for member in expressed_members:
                factor = (
                    float(per_arm_retention[member])
                    if per_arm_retention is not None and member in per_arm_retention
                    else float(multiplier if multiplier is not None else 0.0)
                )
                target_accessible_fractions[member] = max(0.0, min(1.0, factor))
        eff_accessible_weights = dict(base_weights)
        if target_accessible_fractions:
            for m_k, af_v in target_accessible_fractions.items():
                eff_accessible_weights[m_k] = max(0.0, base_weights.get(m_k, 0.0)) * af_v
        paralog_diagnostics = _ec.compute_paralog_diagnostics(
            base_weights,
            families,
            family_members,
            perturbed_members,
            variant_weights=eff_accessible_weights,
        )
    elif perturbation_stage == "ago2_loaded_guide":
        # Stage 2 (Direct scaling on calibrated AGO2-loaded guide weights, competing for / releasing AGO2 slots)
        if direction == "up":
            assert multiplier is not None
            if len(perturbed_members) > 1:
                fam_cal_sum = sum(max(0.0, base_weights.get(m, 0.0)) for m in perturbed_members)
                if fam_cal_sum <= 0:
                    fb_cal = _ec.min_positive_expression(base_weights)
                    variant_weights[canonical] = fb_cal * multiplier
                else:
                    for member in perturbed_members:
                        if base_weights.get(member, 0.0) > 0:
                            variant_weights[member] = base_weights[member] * multiplier
            else:
                b_cal = base_weights.get(canonical, 0.0)
                if b_cal <= 0:
                    b_cal = _ec.min_positive_expression(base_weights)
                variant_weights[canonical] = b_cal * multiplier
        else:
            expressed_members = [m for m in perturbed_members if base_weights.get(m, 0.0) > 0.0]
            if not expressed_members:
                extra_warnings.append(
                    f"All perturbed miRNAs ({', '.join(perturbed_members[:4])}) had zero expression in the input profile; "
                    "downregulation keeps their expression at 0."
                )
            for member in perturbed_members:
                factor = (
                    float(per_arm_retention[member])
                    if per_arm_retention is not None and member in per_arm_retention
                    else float(multiplier if multiplier is not None else 0.0)
                )
                if member in base_weights:
                    variant_weights[member] = max(0.0, base_weights[member]) * factor
            paralog_diagnostics = _ec.compute_paralog_diagnostics(
                base_weights,
                families,
                family_members,
                perturbed_members,
                variant_weights=variant_weights,
            )
    elif direction == "up":
        # Stage 1 (`total_mature_mirna`): scale raw mature abundance FIRST, then apply AGO2 loading calibration `W = b_5p * R^0.72`
        assert multiplier is not None
        perturbed_raw_subset: dict[str, float] = {}
        if len(perturbed_members) > 1:
            fam_base_sum = sum(max(0.0, raw_base_weights.get(m, 0.0)) for m in perturbed_members)
            if fam_base_sum <= 0:
                fallback_base = _ec.min_positive_expression(raw_base_weights)
                perturbed_raw_subset[canonical] = fallback_base * multiplier
                extra_warnings.append(
                    f"All members of seed family ({', '.join(families)}) were absent in the input profile; "
                    f"lowest positive input expression ({fallback_base:g}) was used for {canonical}."
                )
            else:
                for member in perturbed_members:
                    if raw_base_weights.get(member, 0.0) > 0:
                        perturbed_raw_subset[member] = raw_base_weights[member] * multiplier
        else:
            baseline = raw_base_weights.get(canonical, 0.0)
            if baseline <= 0:
                baseline = _ec.min_positive_expression(raw_base_weights)
                extra_warnings.append(
                    f"{canonical} was absent in the input profile; lowest positive input expression ({baseline:g}) was used as baseline."
                )
            perturbed_raw_subset[canonical] = baseline * multiplier
        calibrated_subset = _ec.calibrate_mirna_weights_for_ago2(conn, perturbed_raw_subset, ago2_loading_mode)
        for m_key, m_val in calibrated_subset.items():
            variant_weights[m_key] = m_val
    else:
        # Stage 1 (`total_mature_mirna`) downregulation: apply the IDENTICAL raw-abundance -> `calibrate_mirna_weights_for_ago2`
        # transformation as `direction == "up"` (`down_0_1x -> 0.1^0.72 = 0.190546x`, symmetric to `up_10x -> 10^0.72 = 5.248075x`!)
        perturbed_raw_subset = {}
        expressed_members = [m for m in perturbed_members if raw_base_weights.get(m, 0.0) > 0]
        if len(perturbed_members) > 1:
            if not expressed_members:
                for member in perturbed_members:
                    perturbed_raw_subset[member] = 0.0
                extra_warnings.append(
                    f"All perturbed miRNAs ({', '.join(perturbed_members[:4])}) had zero expression in the input profile; "
                    "downregulation keeps their expression at 0."
                )
            else:
                for member in perturbed_members:
                    factor = (
                        float(per_arm_retention[member])
                        if per_arm_retention is not None and member in per_arm_retention
                        else float(multiplier if multiplier is not None else 0.0)
                    )
                    perturbed_raw_subset[member] = max(0.0, raw_base_weights.get(member, 0.0)) * factor
        else:
            baseline = raw_base_weights.get(canonical, 0.0)
            factor = (
                float(per_arm_retention[canonical])
                if per_arm_retention is not None and canonical in per_arm_retention
                else float(multiplier if multiplier is not None else 0.0)
            )
            if baseline <= 0:
                perturbed_raw_subset[canonical] = 0.0
                extra_warnings.append(
                    f"{canonical} had zero expression in the input profile; downregulation keeps its expression at 0."
                )
            else:
                perturbed_raw_subset[canonical] = baseline * factor

        calibrated_subset = _ec.calibrate_mirna_weights_for_ago2(conn, perturbed_raw_subset, ago2_loading_mode)
        for m_key, m_val in calibrated_subset.items():
            if m_val > 0.0 or m_key in base_weights:
                variant_weights[m_key] = m_val

        paralog_diagnostics = _ec.compute_paralog_diagnostics(
            base_weights,
            families,
            family_members,
            perturbed_members,
            variant_weights=variant_weights,
        )
        if expressed_members and not eff_perturb_family:
            active_siblings = [
                x["mirna"]
                for x in paralog_diagnostics["intactSiblings"]
            ]
            if active_siblings:
                preview = ", ".join(active_siblings[:5]) + ("..." if len(active_siblings) > 5 else "")
                pci_pct = paralog_diagnostics["paralogCompensationIndex"] * 100.0
                extra_warnings.append(
                    f"Note: {len(active_siblings)} family/locus sibling miRNA(s) in {', '.join(families) or canonical} "
                    f"retain active pool weight ({preview}; residual family Ago2 share {pci_pct:.1f}%) and may compensate Ago2 target binding. "
                    "Enable seed-family perturbation (or select LNA-ASO / Tough Decoy / crispr_all_loci_ko) to model pan-family or multi-locus inhibition."
                )

    return {
        "canonical": canonical,
        "families": families,
        "family_members": family_members,
        "perturb_family": eff_perturb_family,
        "perturbed_members": perturbed_members,
        "perturbation_stage": perturbation_stage,
        "target_accessible_fractions": target_accessible_fractions,
        "per_arm_retention": per_arm_retention,
        "deleted_loci_info": deleted_loci_info,
        "locus_diagnostics": locus_diagnostics,
        "cluster_id": cluster_id,
        "cluster_label": cluster_label,
        "paralog_diagnostics": paralog_diagnostics,
        "variant_weights": variant_weights,
        "warnings": extra_warnings,
    }


VALID_POST_AGO2_IP_DENOMINATOR_SCOPES: frozenset[str] = frozenset(
    {"all_sequenced_ago2_guides", "annotated_mirna_guides", "total_cellular_ago2", "targeted_partial_panel"}
)


def parse_ago2_ip_replicate_aggregation_mode(raw_mode: Any) -> str:
    """Normalize explicit AGO2-IP multi-column aggregation mode ('biological_replicates' vs 'technical_pool')."""
    if raw_mode in (None, ""):
        return DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE
    m_str = str(raw_mode).strip().lower()
    if m_str in {"biological_replicates", "equal_weight_biological_replicates", "per_library_normalized"}:
        return "biological_replicates"
    if m_str in {"technical_pool", "technical_lanes_pool", "pooled_reads", "sum_reads"}:
        return "technical_pool"
    raise ValueError(
        f"AGO2-IP replicateAggregationMode must be one of {sorted(_ec.VALID_AGO2_IP_REPLICATE_AGGREGATION_MODES)}."
    )


def _parse_ago2_ip_table_preserving_denominator(
    conn: sqlite3.Connection,
    *,
    raw_counts: dict[str, Any] | None = None,
    raw_csv: str = "",
    replicate_aggregation_mode: str = DEFAULT_AGO2_IP_REPLICATE_AGGREGATION_MODE,
    sample_column: str | None = None,
) -> dict[str, Any]:
    """Unified AGO2-IP guide table parser shared identically by Baseline A (`inputType='ago2_ip'`) and Post-Perturbation B (`postPerturbationAgo2Ip`).

    Strictly preserves:
      1) ALL sequenced reads in the measurement denominator (`totalSequencedReads = annotatedReads + unannotatedReads`),
         mapping unannotated/unknown guide rows onto `INERT_UNANNOTATED_AGO2_IP_ID` so novel/unregistered guides retain their
         physical loaded-AGO2 mass instead of throwing in dict mode or silently shrinking the denominator in CSV mode!
      2) Explicit panel membership (`panelMemberIds`) independent of count value (`fv >= 0.0`), so a panel guide measured at
         `0` stays inside the measured panel and NEVER receives outside-panel AGO2 mass (`continuous as count -> 0+`)!
      3) Explicit separation between `biological_replicates` (each library column normalized to a closed composition BEFORE
         equal-weight averaging, completely invariant to single-replicate resequencing depth while preserving between-replicate
         SE & min-max range) and `technical_pool` (same-specimen lane pooling via raw count summation).
    """
    agg_mode = parse_ago2_ip_replicate_aggregation_mode(replicate_aggregation_mode)
    raw_col_vectors: list[list[tuple[str, float]]] = []
    if isinstance(raw_counts, dict) and raw_counts:
        col0: list[tuple[str, float]] = []
        for k_m, v_m in raw_counts.items():
            name_raw = str(k_m or "").strip()
            if not name_raw:
                continue
            fv = float(v_m)
            if not math.isfinite(fv) or fv < 0.0:
                raise ValueError(f"AGO2-IP guideCounts[{k_m!r}] must be finite and >= 0.")
            col0.append((name_raw, fv))
        raw_col_vectors.append(col0)
    elif raw_csv:
        dialect = _ec.sniff_dialect(raw_csv)
        rows_c = [
            [cell.strip() for cell in row]
            for row in csv.reader(io.StringIO(raw_csv), dialect)
            if any(cell.strip() for cell in row)
        ]
        if not rows_c:
            raise ValueError("AGO2-IP table input is empty.")
        start_r = 0
        header_cells: list[str] | None = None
        if len(rows_c[0]) >= 2 and _ec.parse_float(rows_c[0][1]) is None:
            start_r = 1
            header_cells = rows_c[0]
        data_rows = rows_c[start_r:]
        if not data_rows:
            raise ValueError("AGO2-IP table input has header only and zero count rows.")
        selected_col_offset: int | None = None
        if sample_column and sample_column.strip():
            if header_cells is None:
                raise ValueError(f"AGO2-IP sampleColumn '{sample_column}' requested on headerless table.")
            hdr_tail = [c.strip() for c in header_cells[1:]]
            matches_sc = [idx_h for idx_h, hc in enumerate(hdr_tail) if hc.lower() == sample_column.strip().lower()]
            if len(matches_sc) != 1:
                raise ValueError(
                    f"AGO2-IP sampleColumn '{sample_column}' was not uniquely found in header {hdr_tail}."
                )
            selected_col_offset = matches_sc[0]
        expected_n_cols: int | None = None
        for r_idx, r_cells in enumerate(data_rows, start=start_r + 1):
            if len(r_cells) < 2:
                raise ValueError(f"AGO2-IP table line {r_idx} requires miRNA and numeric count columns.")
            nm_c = r_cells[0].strip()
            if not nm_c:
                continue
            vals_row = [_ec.parse_float(tok) for tok in r_cells[1:] if tok != ""]
            if not vals_row or any(vv is None for vv in vals_row):
                raise ValueError(f"AGO2-IP table line {r_idx} contains non-numeric count value.")
            clean_vals = [float(vv) for vv in vals_row if vv is not None]
            if any((not math.isfinite(vv) or vv < 0.0) for vv in clean_vals):
                raise ValueError(f"AGO2-IP table line {r_idx} counts must be finite and >= 0.")
            if selected_col_offset is not None:
                if selected_col_offset >= len(clean_vals):
                    raise ValueError(
                        f"AGO2-IP table line {r_idx} has {len(clean_vals)} count columns, missing sampleColumn '{sample_column}'."
                    )
                clean_vals = [clean_vals[selected_col_offset]]
            if expected_n_cols is None:
                expected_n_cols = len(clean_vals)
                raw_col_vectors = [[] for _ in range(expected_n_cols)]
            elif len(clean_vals) != expected_n_cols:
                raise ValueError(
                    f"AGO2-IP table line {r_idx} has {len(clean_vals)} count columns, expected {expected_n_cols}."
                )
            for c_idx, vv_c in enumerate(clean_vals):
                raw_col_vectors[c_idx].append((nm_c, vv_c))

    if not raw_col_vectors:
        raise ValueError("AGO2-IP counts must have positive total sequenced count.")

    alias_map = _ec.read_alias_map(conn)
    seq_idx: tuple[dict[str, list[str]], list[int]] | None = None
    seq_idx_loaded = False
    label_resolution_cache: dict[str, tuple[str, ...]] = {}
    table_raw_lower = {
        _ec.name_key(nm_r)
        for col_v in raw_col_vectors
        for nm_r, _fv_r in col_v
        if nm_r and not is_sequencing_qc_artifact_token(nm_r)
    }

    def _resolve_guide_labels(raw_label: str) -> tuple[str, ...]:
        nonlocal seq_idx, seq_idx_loaded
        if raw_label == _ec.INERT_UNANNOTATED_AGO2_IP_ID:
            return ()
        if raw_label in label_resolution_cache:
            return label_resolution_cache[raw_label]
        cands_m, matched_m = resolve_human_mirna_token(
            raw_label, alias_map, conn=conn, table_raw_lower=table_raw_lower
        )
        resolved_tup: tuple[str, ...] = ()
        if matched_m and cands_m:
            resolved_tup = tuple(cands_m)
        else:
            lbl_up = raw_label.strip().upper()
            if len(lbl_up) >= _ec.MIN_SEQUENCE_MATCH_LENGTH and set(lbl_up) <= {"A", "C", "G", "U", "T", "N"}:
                if not seq_idx_loaded:
                    seq_idx_loaded = True
                    try:
                        seq_idx = _ec.mirna_sequence_index(conn)
                    except ValueError:
                        seq_idx = None
                if seq_idx is not None:
                    seq_cands = _ec.assign_read_to_mirnas(raw_label, seq_idx)
                    if seq_cands:
                        resolved_tup = tuple(dict.fromkeys(seq_cands))
        label_resolution_cache[raw_label] = resolved_tup
        return resolved_tup

    panel_member_ids: set[str] = set()
    per_lib_parsed: list[dict[str, Any]] = []
    qc_excluded_by_label_tot: dict[str, float] = {}
    for lib_idx, col_pairs in enumerate(raw_col_vectors, start=1):
        annot_c: dict[str, float] = {}
        unannot_c: dict[str, float] = {}
        qc_c: dict[str, float] = {}
        for raw_label, fv in col_pairs:
            if is_sequencing_qc_artifact_token(raw_label):
                qc_c[raw_label] = qc_c.get(raw_label, 0.0) + fv
                qc_excluded_by_label_tot[raw_label] = qc_excluded_by_label_tot.get(raw_label, 0.0) + fv
                continue
            cans_m = _resolve_guide_labels(raw_label)
            if cans_m:
                share_fv = fv / float(len(cans_m))
                for can_m in cans_m:
                    panel_member_ids.add(can_m)
                    annot_c[can_m] = annot_c.get(can_m, 0.0) + share_fv
            else:
                unannot_c[raw_label] = unannot_c.get(raw_label, 0.0) + fv
        pos_a_c = {cm: val for cm, val in annot_c.items() if val > 0.0}
        pos_u_c = {lb: val for lb, val in unannot_c.items() if val > 0.0}
        ar_c = math.fsum(pos_a_c.values())
        ur_c = math.fsum(pos_u_c.values())
        tr_c = ar_c + ur_c
        if tr_c <= 0.0:
            raise ValueError(f"AGO2-IP library column {lib_idx} must have positive total sequenced count.")
        per_lib_parsed.append(
            {
                "annotatedByGuide": annot_c,
                "positiveAnnotatedByGuide": pos_a_c,
                "unannotatedByLabel": pos_u_c,
                "qcExcludedByLabel": {k_q: v_q for k_q, v_q in qc_c.items() if v_q > 0.0},
                "annotatedReads": ar_c,
                "unannotatedReads": ur_c,
                "qcExcludedReads": math.fsum(v_q for v_q in qc_c.values() if v_q > 0.0),
                "totalReads": tr_c,
            }
        )

    n_libs = len(per_lib_parsed)
    all_guides_sorted = sorted(panel_member_ids)
    all_unannot_sorted = sorted({lb for lp in per_lib_parsed for lb in lp["unannotatedByLabel"]})
    raw_total_reads_sum = math.fsum(float(lp["totalReads"]) for lp in per_lib_parsed)
    raw_annot_reads_sum = math.fsum(float(lp["annotatedReads"]) for lp in per_lib_parsed)
    raw_unannot_reads_sum = math.fsum(float(lp["unannotatedReads"]) for lp in per_lib_parsed)

    rep_se_total_denom: dict[str, float] | None = None
    rep_range_total_denom: dict[str, list[float]] | None = None
    rep_se_annot_denom: dict[str, float] | None = None
    rep_range_annot_denom: dict[str, list[float]] | None = None
    annotated_only_equal_pi: dict[str, float] | None = None

    if n_libs >= 2 and agg_mode == "biological_replicates":
        # Normalize WITHIN each biological replicate library first, then take equal-weight mean across libraries!
        mean_lib_depth = raw_total_reads_sum / float(n_libs)
        annotated_by_guide = {}
        rep_se_total_denom = {}
        rep_range_total_denom = {}
        for cm in all_guides_sorted:
            sh_vec = [float(lp["annotatedByGuide"].get(cm, 0.0)) / float(lp["totalReads"]) for lp in per_lib_parsed]
            mu_sh = math.fsum(sh_vec) / float(n_libs)
            var_sh = math.fsum((x - mu_sh) ** 2 for x in sh_vec) / float(n_libs - 1)
            annotated_by_guide[cm] = mean_lib_depth * mu_sh
            rep_se_total_denom[cm] = round(math.sqrt(var_sh / float(n_libs)), 8)
            rep_range_total_denom[cm] = [round(min(sh_vec), 8), round(max(sh_vec), 8)]
        unannotated_by_label = {}
        for lb in all_unannot_sorted:
            ush_vec = [float(lp["unannotatedByLabel"].get(lb, 0.0)) / float(lp["totalReads"]) for lp in per_lib_parsed]
            unannotated_by_label[lb] = mean_lib_depth * (math.fsum(ush_vec) / float(n_libs))
        if all(float(lp["annotatedReads"]) > 0.0 for lp in per_lib_parsed):
            annotated_only_equal_pi = {}
            rep_se_annot_denom = {}
            rep_range_annot_denom = {}
            for cm in all_guides_sorted:
                ash_vec = [float(lp["annotatedByGuide"].get(cm, 0.0)) / float(lp["annotatedReads"]) for lp in per_lib_parsed]
                mu_ash = math.fsum(ash_vec) / float(n_libs)
                var_ash = math.fsum((x - mu_ash) ** 2 for x in ash_vec) / float(n_libs - 1)
                if mu_ash > 0.0:
                    annotated_only_equal_pi[cm] = mu_ash
                rep_se_annot_denom[cm] = round(math.sqrt(var_ash / float(n_libs)), 8)
                rep_range_annot_denom[cm] = [round(min(ash_vec), 8), round(max(ash_vec), 8)]
    else:
        # Single library OR explicit `technical_pool` (same-sample lane summation)
        annotated_by_guide = {
            cm: math.fsum(float(lp["annotatedByGuide"].get(cm, 0.0)) for lp in per_lib_parsed)
            for cm in all_guides_sorted
        }
        unannotated_by_label = {
            lb: math.fsum(float(lp["unannotatedByLabel"].get(lb, 0.0)) for lp in per_lib_parsed)
            for lb in all_unannot_sorted
        }

    pos_annotated = {cm: val for cm, val in annotated_by_guide.items() if val > 0.0}
    pos_unannotated = {lb: val for lb, val in unannotated_by_label.items() if val > 0.0}
    annot_reads = math.fsum(pos_annotated.values())
    unannot_reads = math.fsum(pos_unannotated.values())
    total_reads = annot_reads + unannot_reads
    if total_reads <= 0.0:
        raise ValueError("AGO2-IP counts must have positive total sequenced count.")
    pos_qc_excluded = {k_q: v_q for k_q, v_q in qc_excluded_by_label_tot.items() if v_q > 0.0}
    qc_excluded_reads = math.fsum(pos_qc_excluded.values())
    return {
        "panelMemberIds": all_guides_sorted,
        "zeroMeasuredPanelGuides": sorted(cm for cm in all_guides_sorted if annotated_by_guide.get(cm, 0.0) <= 0.0),
        "annotatedByGuide": annotated_by_guide,
        "positiveAnnotatedByGuide": pos_annotated,
        "unannotatedByLabel": pos_unannotated,
        "qcExcludedArtifactByLabel": pos_qc_excluded,
        "qcExcludedArtifactReads": qc_excluded_reads,
        "annotatedReads": annot_reads,
        "unannotatedReads": unannot_reads,
        "totalReads": total_reads,
        "rawTotalSequencedReadsSum": raw_total_reads_sum,
        "rawAnnotatedReadsSum": raw_annot_reads_sum,
        "rawUnannotatedReadsSum": raw_unannot_reads_sum,
        "parsedLibraryColumnCount": n_libs,
        "replicateAggregationMode": agg_mode,
        "perLibraryTotalReads": [round(float(lp["totalReads"]), 6) for lp in per_lib_parsed],
        "perReplicateShareSeTotalDenom": rep_se_total_denom,
        "perReplicateShareRangeTotalDenom": rep_range_total_denom,
        "perReplicateShareSeAnnotatedDenom": rep_se_annot_denom,
        "perReplicateShareRangeAnnotatedDenom": rep_range_annot_denom,
        "annotatedOnlyEqualWeightPi": annotated_only_equal_pi,
    }


def parse_baseline_ago2_ip_payload(
    conn: sqlite3.Connection,
    payload: dict[str, Any],
    *,
    raw_base_ip_spec: Any = None,
    transient_input_path: Path | None = None,
    transient_source_label: str | None = None,
    default_cellular_occupancy: float = DEFAULT_ACTIVE_MIRNA_FRACTION,
    explicit_occupancy_measured: bool = False,
) -> dict[str, Any]:
    """Parse Baseline A (`inputType == 'ago2_ip'`) through the identical denominator-preserving AGO2-IP parser as Post-Perturbation B."""
    spec = raw_base_ip_spec if isinstance(raw_base_ip_spec, dict) else {}
    opts_in = payload.get("options") if isinstance(payload.get("options"), dict) else {}
    denom_scope = str(spec.get("denominatorScope") or payload.get("denominatorScope") or "all_sequenced_ago2_guides").strip().lower()
    if denom_scope not in VALID_POST_AGO2_IP_DENOMINATOR_SCOPES:
        raise ValueError(f"AGO2-IP denominatorScope must be one of {sorted(VALID_POST_AGO2_IP_DENOMINATOR_SCOPES)}.")
    rep_agg_mode = parse_ago2_ip_replicate_aggregation_mode(
        spec.get("replicateAggregationMode")
        or payload.get("replicateAggregationMode")
        or opts_in.get("replicateAggregationMode")
    )

    raw_occ = (
        spec.get("observedCellularAgo2OccupancyFraction")
        if spec.get("observedCellularAgo2OccupancyFraction") not in (None, "")
        else (
            payload.get("observedCellularAgo2OccupancyFraction")
            if payload.get("observedCellularAgo2OccupancyFraction") not in (None, "")
            else opts_in.get("observedCellularAgo2OccupancyFraction")
        )
    )
    if raw_occ not in (None, ""):
        applied_occ = float(raw_occ)
        if not math.isfinite(applied_occ) or not (0.0 < applied_occ <= 1.0):
            raise ValueError("observedCellularAgo2OccupancyFraction must be in (0.0, 1.0].")
        occ_source = "observed_baseline_ago2_occupancy"
        occ_measured = True
    else:
        applied_occ = float(default_cellular_occupancy)
        occ_measured = bool(explicit_occupancy_measured)
        occ_source = (
            "explicit_baseline_ago2_ip_active_fraction"
            if occ_measured
            else "unmeasured_model_default_capped"
        )

    raw_panel_sh = (
        spec.get("observedPanelLoadedShare")
        if spec.get("observedPanelLoadedShare") not in (None, "")
        else payload.get("observedPanelLoadedShare")
    )
    obs_panel_sh: float | None = None
    if raw_panel_sh not in (None, ""):
        obs_panel_sh = float(raw_panel_sh)
        if not math.isfinite(obs_panel_sh) or not (0.0 < obs_panel_sh <= 1.0):
            raise ValueError("observedPanelLoadedShare must be in (0.0, 1.0].")
        if denom_scope in {"all_sequenced_ago2_guides", "total_cellular_ago2"} and obs_panel_sh < 1.0 - 1e-9:
            raise ValueError(
                f"AGO2-IP contradiction: observedPanelLoadedShare={obs_panel_sh} (< 1.0) conflicts with denominatorScope='{denom_scope}'."
            )

    raw_counts = (
        spec.get("guideCounts")
        if spec.get("guideCounts") is not None
        else (spec.get("mirnaCounts") if spec.get("mirnaCounts") is not None else payload.get("guideCounts"))
    )
    raw_csv = str(spec.get("csvText") or "").strip()
    sample_col_a = str(
        spec.get("sampleColumn")
        or payload.get("sampleColumn")
        or payload.get("mirnaValueColumn")
        or opts_in.get("mirnaValueColumn")
        or ""
    ).strip() or None
    source_label = str(spec.get("sampleId") or payload.get("fileName") or transient_source_label or "baseline_ago2_ip").strip()
    warn_list: list[str] = []

    raw_rep_list_a = spec.get("replicateGuideCounts")
    if isinstance(raw_rep_list_a, list) and raw_rep_list_a:
        if not all(isinstance(x, dict) and x for x in raw_rep_list_a):
            raise ValueError("baselineAgo2Ip.replicateGuideCounts must be a non-empty list of guide count dicts.")
        parsed_reps_a = [
            _parse_ago2_ip_table_preserving_denominator(conn, raw_counts=rt, replicate_aggregation_mode="technical_pool")
            for rt in raw_rep_list_a
        ]
        n_ra = len(parsed_reps_a)
        p_ids_a = sorted({cm for pr in parsed_reps_a for cm in pr["panelMemberIds"]})
        u_ids_a = sorted({lb for pr in parsed_reps_a for lb in pr["unannotatedByLabel"]})
        tot_sum_a = math.fsum(float(pr["totalReads"]) for pr in parsed_reps_a)
        if n_ra >= 2 and rep_agg_mode == "biological_replicates":
            m_depth_a = tot_sum_a / float(n_ra)
            ann_a = {
                cm: m_depth_a * (math.fsum(float(pr["annotatedByGuide"].get(cm, 0.0)) / float(pr["totalReads"]) for pr in parsed_reps_a) / float(n_ra))
                for cm in p_ids_a
            }
            una_a = {
                lb: m_depth_a * (math.fsum(float(pr["unannotatedByLabel"].get(lb, 0.0)) / float(pr["totalReads"]) for pr in parsed_reps_a) / float(n_ra))
                for lb in u_ids_a
            }
            se_a = {}
            rng_a = {}
            for cm in p_ids_a:
                sv = [float(pr["annotatedByGuide"].get(cm, 0.0)) / float(pr["totalReads"]) for pr in parsed_reps_a]
                mu = math.fsum(sv) / float(n_ra)
                vr = math.fsum((x - mu) ** 2 for x in sv) / float(n_ra - 1)
                se_a[cm] = round(math.sqrt(vr / float(n_ra)), 8)
                rng_a[cm] = [round(min(sv), 8), round(max(sv), 8)]
        else:
            ann_a = {cm: math.fsum(float(pr["annotatedByGuide"].get(cm, 0.0)) for pr in parsed_reps_a) for cm in p_ids_a}
            una_a = {lb: math.fsum(float(pr["unannotatedByLabel"].get(lb, 0.0)) for pr in parsed_reps_a) for lb in u_ids_a}
            se_a = None
            rng_a = None
        pos_a_m = {cm: v for cm, v in ann_a.items() if v > 0.0}
        pos_u_m = {lb: v for lb, v in una_a.items() if v > 0.0}
        ar_m = math.fsum(pos_a_m.values())
        ur_m = math.fsum(pos_u_m.values())
        tbl_parsed = {
            "panelMemberIds": p_ids_a,
            "zeroMeasuredPanelGuides": sorted(cm for cm in p_ids_a if ann_a.get(cm, 0.0) <= 0.0),
            "annotatedByGuide": ann_a,
            "positiveAnnotatedByGuide": pos_a_m,
            "unannotatedByLabel": pos_u_m,
            "annotatedReads": ar_m,
            "unannotatedReads": ur_m,
            "totalReads": ar_m + ur_m,
            "rawTotalSequencedReadsSum": tot_sum_a,
            "parsedLibraryColumnCount": n_ra,
            "replicateAggregationMode": rep_agg_mode,
            "perLibraryTotalReads": [round(float(pr["totalReads"]), 6) for pr in parsed_reps_a],
            "perReplicateShareSeTotalDenom": se_a,
            "perReplicateShareRangeTotalDenom": rng_a,
            "perReplicateShareSeAnnotatedDenom": None,
            "perReplicateShareRangeAnnotatedDenom": None,
            "annotatedOnlyEqualWeightPi": None,
        }
        input_fmt = "ago2_ip_replicate_dicts"
    elif isinstance(raw_counts, dict) and raw_counts:
        tbl_parsed = _parse_ago2_ip_table_preserving_denominator(
            conn, raw_counts=raw_counts, replicate_aggregation_mode=rep_agg_mode
        )
        input_fmt = "ago2_ip_dict"
    elif raw_csv:
        tbl_parsed = _parse_ago2_ip_table_preserving_denominator(
            conn, raw_csv=raw_csv, replicate_aggregation_mode=rep_agg_mode, sample_column=sample_col_a
        )
        input_fmt = "ago2_ip_table"
    else:
        # Extract inline CSV/table or FASTA/FASTQ from standard Step 1 payload fields
        table_text: str | None = None
        if transient_input_path is not None:
            fmt_p = _ec.detect_text_input_format("", transient_input_path.name)
            if fmt_p == "table" and not "".join(transient_input_path.suffixes).lower().endswith(".zip"):
                with _ec.open_sequence_text_path(transient_input_path) as fh_ip:
                    table_text = fh_ip.read(_ec.MAX_INLINE_DECOMPRESSED_BYTES + 1)
                source_label = transient_source_label or str(transient_input_path)
        elif payload.get("fileContentBase64"):
            raw_b = base64.b64decode(str(payload["fileContentBase64"]), validate=True)
            fn_b = str(payload.get("fileName") or "")
            suf_b = "".join(Path(fn_b).suffixes).lower()
            if not suf_b.endswith(".zip"):
                txt_b = _ec.gzip_decompress_limited(raw_b).decode("utf-8", errors="replace") if suf_b.endswith(".gz") else raw_b.decode("utf-8", errors="replace")
                if _ec.detect_text_input_format(txt_b, fn_b) == "table":
                    table_text = txt_b
        elif not payload.get("demoInput") and not _ec.server_file_path_from_payload(payload):
            txt_in = str(payload.get("fileText") or payload.get("pastedText") or "")
            if _ec.detect_text_input_format(txt_in, str(payload.get("fileName") or "")) == "table":
                table_text = txt_in

        if table_text is not None:
            tbl_parsed = _parse_ago2_ip_table_preserving_denominator(
                conn, raw_csv=table_text, replicate_aggregation_mode=rep_agg_mode, sample_column=sample_col_a
            )
            input_fmt = "table"
        else:
            seq_parsed = _ec.parse_mirna_payload(
                conn,
                payload,
                transient_input_path=transient_input_path,
                transient_source_label=transient_source_label,
            )
            warn_list.extend(seq_parsed.warnings)
            by_m_seq: dict[str, float] = {}
            for r_sq in seq_parsed.rows:
                by_m_seq[r_sq.canonical_name] = by_m_seq.get(r_sq.canonical_name, 0.0) + float(r_sq.value)
            unmap_est = 0.0
            for w_s in seq_parsed.warnings:
                m_un = re.match(r"^([0-9.]+)\s+read molecules were not assigned", w_s)
                if m_un:
                    unmap_est += float(m_un.group(1))
            unannot_seq = {"unmapped_sequence_reads": unmap_est} if unmap_est > 0.0 else {}
            annot_r_sq = math.fsum(by_m_seq.values())
            tbl_parsed = {
                "panelMemberIds": sorted(by_m_seq.keys()),
                "zeroMeasuredPanelGuides": [],
                "annotatedByGuide": by_m_seq,
                "positiveAnnotatedByGuide": {k: v for k, v in by_m_seq.items() if v > 0.0},
                "unannotatedByLabel": unannot_seq,
                "annotatedReads": annot_r_sq,
                "unannotatedReads": unmap_est,
                "totalReads": annot_r_sq + unmap_est,
            }
            input_fmt = seq_parsed.input_format
            source_label = seq_parsed.source_label

    pos_annot: dict[str, float] = tbl_parsed["positiveAnnotatedByGuide"]
    unannot_map: dict[str, float] = tbl_parsed["unannotatedByLabel"]
    tot_reads = float(tbl_parsed["totalReads"])
    annot_reads = float(tbl_parsed["annotatedReads"])
    unannot_reads = float(tbl_parsed["unannotatedReads"])
    unannot_labels = sorted(unannot_map.keys())

    if denom_scope == "annotated_mirna_guides" and unannot_reads > 0.0:
        if annot_reads <= 0.0:
            raise ValueError("Baseline AGO2-IP with denominatorScope='annotated_mirna_guides' has 0 annotated guide reads.")
        panel_denom = annot_reads
        ann_eq_pi_a = tbl_parsed.get("annotatedOnlyEqualWeightPi")
        if isinstance(ann_eq_pi_a, dict) and ann_eq_pi_a:
            panel_pi = dict(ann_eq_pi_a)
        else:
            panel_pi = {cm: val / panel_denom for cm, val in sorted(pos_annot.items())}
        warn_list.append(
            f"基準AGO2-IP未登録ガイド除外注記 [annotated_denominator_selected]: 未登録ガイド {len(unannot_labels)}種 "
            f"({unannot_reads:g}/{tot_reads:g} reads) を denominatorScope='annotated_mirna_guides' に従い除外しました。"
        )
    else:
        panel_denom = tot_reads
        panel_pi = {cm: val / panel_denom for cm, val in sorted(pos_annot.items())}
        if unannot_reads > 0.0:
            un_sh = unannot_reads / panel_denom
            panel_pi[_ec.INERT_UNANNOTATED_AGO2_IP_ID] = un_sh
            warn_list.append(
                f"基準AGO2-IP未同定ガイド質量保持 [unannotated_ago2_ip_mass_retained]: 未登録ガイド {len(unannot_labels)}種 "
                f"({unannot_reads:g}/{tot_reads:g} reads, {un_sh * 100.0:.2f}%) を測定分母から除外せず不活性装填AGO2質量として保存しました。"
            )

    outside_panel_sh = 0.0
    outside_mass_unk = False
    if denom_scope == "targeted_partial_panel" or obs_panel_sh is not None:
        if obs_panel_sh is not None:
            outside_panel_sh = max(0.0, 1.0 - obs_panel_sh)
            pi_a = {cm: obs_panel_sh * p for cm, p in panel_pi.items()}
            if outside_panel_sh > 1e-15:
                pi_a[_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID] = pi_a.get(_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID, 0.0) + outside_panel_sh
        else:
            outside_mass_unk = True
            outside_panel_sh = 0.50
            pi_a = {cm: 0.50 * p for cm, p in panel_pi.items()}
            pi_a[_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID] = pi_a.get(_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID, 0.0) + 0.50
            warn_list.append(
                "基準部分パネルAGO2-IP未同定質量注意 [partial_panel_outside_mass_unknown]: observedPanelLoadedShare が未指定のため "
                "パネル外質量を公称 50% として保持しました。"
            )
    else:
        pi_a = dict(panel_pi)

    scale_reads = panel_denom if (denom_scope not in {"targeted_partial_panel"} and obs_panel_sh is None) else (tot_reads / max(1e-9, obs_panel_sh or 0.50))
    weights_a = {cm: scale_reads * p_v for cm, p_v in sorted(pi_a.items()) if p_v > 0.0}
    n_libs_a = int(tbl_parsed.get("parsedLibraryColumnCount") or 1)
    rep_se_a_out = (
        tbl_parsed.get("perReplicateShareSeAnnotatedDenom")
        if (denom_scope == "annotated_mirna_guides" and tbl_parsed.get("perReplicateShareSeAnnotatedDenom") is not None)
        else tbl_parsed.get("perReplicateShareSeTotalDenom")
    )
    rep_rng_a_out = (
        tbl_parsed.get("perReplicateShareRangeAnnotatedDenom")
        if (denom_scope == "annotated_mirna_guides" and tbl_parsed.get("perReplicateShareRangeAnnotatedDenom") is not None)
        else tbl_parsed.get("perReplicateShareRangeTotalDenom")
    )
    if obs_panel_sh is not None and rep_se_a_out is not None:
        rep_se_a_out = {mk: round(obs_panel_sh * sv, 8) for mk, sv in rep_se_a_out.items()}
    if obs_panel_sh is not None and rep_rng_a_out is not None:
        rep_rng_a_out = {mk: [round(obs_panel_sh * rv[0], 8), round(obs_panel_sh * rv[1], 8)] for mk, rv in rep_rng_a_out.items()}
    prov_a = {
        "sampleId": str(spec.get("sampleId") or source_label),
        "denominatorScope": denom_scope,
        "replicateAggregationMode": rep_agg_mode,
        "parsedLibraryColumnCount": n_libs_a,
        "perLibraryTotalReads": tbl_parsed.get("perLibraryTotalReads"),
        "perReplicateShareSeByGuide": rep_se_a_out,
        "perReplicateShareRangeByGuide": rep_rng_a_out,
        "observationStage": "post_loading_ago2_ip_measured",
        "supplyToLoadingCalibrationApplied": False,
        "panelMemberIds": list(tbl_parsed["panelMemberIds"]),
        "zeroMeasuredPanelGuides": list(tbl_parsed["zeroMeasuredPanelGuides"]),
        "totalSequencedReads": round(float(tbl_parsed.get("rawTotalSequencedReadsSum") or tot_reads), 6),
        "annotatedGuideReads": round(annot_reads, 6),
        "unannotatedGuideReads": round(unannot_reads, 6),
        "qcExcludedArtifactReads": round(float(tbl_parsed.get("qcExcludedArtifactReads") or 0.0), 6),
        "qcExcludedArtifactNames": sorted((tbl_parsed.get("qcExcludedArtifactByLabel") or {}).keys()),
        "unannotatedGuideNames": unannot_labels,
        "unannotatedLoadedShare": round(float(pi_a.get(_ec.INERT_UNANNOTATED_AGO2_IP_ID, 0.0)), 6),
        "outsidePanelLoadedShare": round(outside_panel_sh, 6),
        "observedPanelLoadedShare": round(obs_panel_sh, 6) if obs_panel_sh is not None else None,
        "outsidePanelMassUnknown": outside_mass_unk,
        "observedCellularAgo2OccupancyFraction": round(float(raw_occ), 6) if raw_occ not in (None, "") else None,
        "appliedCellularAgo2OccupancyFraction": round(applied_occ, 6),
        "cellularOccupancyObserved": occ_measured,
        "cellularOccupancySource": occ_source,
    }
    return {
        "weights": weights_a,
        "composition": pi_a,
        "appliedCellularOccupancy": applied_occ,
        "cellularOccupancyObserved": occ_measured,
        "provenance": prov_a,
        "warnings": warn_list,
        "inputFormat": input_fmt,
        "sourceLabel": source_label,
    }


def parse_post_perturbation_ago2_ip(
    conn: sqlite3.Connection,
    raw_post_ip: Any,
    *,
    raw_measured_flag: bool,
    baseline_input_type: str,
    base_weights: dict[str, float],
    perturbed_members: list[str],
    canonical: str,
) -> dict[str, Any]:
    """Validate post-perturbation AGO2-IP empirical evidence and decouple guide composition from cellular AGO2 occupancy.

    Enforces four physical & statistical invariants (Reviewer Items 1 & 4):
      1) `guideCounts` (dict) and `csvText` (CSV) share ONE identical denominator-preserving parser; unannotated/novel
         guide reads remain in the denominator (`INERT_UNANNOTATED_AGO2_IP_ID`) with physical AGO2 mass instead of
         erroring in dict mode or dropping out of the denominator in CSV mode!
      2) Partial panels (`targeted_partial_panel`) allocate `observedPanelLoadedShare * panel_pi` to panel guides and
         preserve `(1 - observedPanelLoadedShare)` on outside-panel guides (`INERT_OUTSIDE_PANEL_AGO2_IP_ID` when
         baseline has no named outside-panel guides). When `observedPanelLoadedShare` is omitted on a partial panel,
         `outsidePanelMassUnknown` is ALWAYS `True` regardless of baseline guide naming!
      3) Contradictory simultaneous inputs (`guideCounts` + `csvText`, or counts + discordant `observedPerturbedLoadedShare`,
         or `observedPanelLoadedShare < 1` under `all_sequenced_ago2_guides`) are explicitly rejected.
      4) Replicate uncertainty status is explicitly tracked (`per_replicate_empirical_se` vs `summary_counts_only_between_replicate_variance_unestimated`).
    """
    warn_list: list[str] = []
    if raw_post_ip in (None, "", False):
        if raw_measured_flag:
            warn_list.append(
                "摂動後AGO2-IP実測未検証 [post_ago2_ip_evidence_missing]: measuredPostAgo2Ip=True が指定されましたが、"
                "処置後AGO2-IP実測データ (postPerturbationAgo2Ip: sampleId, replicateCount, denominatorScope, "
                "guideCounts/csvText または observedPerturbedLoadedShare) が未入力のため、実測済みとは判定せず用量感度解析を継続実行しました。"
            )
        return {
            "measured": False,
            "provenance": None,
            "override_weights": None,
            "composition_by_mirna": None,
            "observed_cellular_occupancy": None,
            "outside_panel_mass_unknown": False,
            "outside_panel_grid_compositions": None,
            "warnings": warn_list,
        }
    if not isinstance(raw_post_ip, dict):
        raise ValueError("postPerturbationAgo2Ip must be an object containing sampleId, replicateCount, denominatorScope, and observed AGO2-IP measurements.")

    sample_id = str(raw_post_ip.get("sampleId") or "").strip()
    if not sample_id:
        raise ValueError("postPerturbationAgo2Ip.sampleId is required.")
    raw_rep = raw_post_ip.get("replicateCount")
    if raw_rep in (None, ""):
        raise ValueError("postPerturbationAgo2Ip.replicateCount (>= 1) is required.")
    rep_count = int(raw_rep)
    if rep_count < 1:
        raise ValueError("postPerturbationAgo2Ip.replicateCount must be >= 1.")
    denom_scope = str(raw_post_ip.get("denominatorScope") or "").strip().lower()
    if denom_scope not in VALID_POST_AGO2_IP_DENOMINATOR_SCOPES:
        raise ValueError(
            f"postPerturbationAgo2Ip.denominatorScope must be one of {sorted(VALID_POST_AGO2_IP_DENOMINATOR_SCOPES)}."
        )
    exposure_assay_type = str(raw_post_ip.get("exposureAssayType") or "ago2_ip_rip").strip().lower()
    if exposure_assay_type not in VALID_POST_EXPOSURE_ASSAY_TYPES:
        raise ValueError(
            f"postPerturbationAgo2Ip.exposureAssayType must be one of {sorted(VALID_POST_EXPOSURE_ASSAY_TYPES)}."
        )

    obs_cell_occ: float | None = None
    if raw_post_ip.get("observedCellularAgo2OccupancyFraction") not in (None, ""):
        obs_cell_occ = float(raw_post_ip["observedCellularAgo2OccupancyFraction"])
        if not math.isfinite(obs_cell_occ) or not (0.0 < obs_cell_occ <= 1.0):
            raise ValueError("postPerturbationAgo2Ip.observedCellularAgo2OccupancyFraction must be in (0.0, 1.0].")

    obs_panel_share: float | None = None
    if raw_post_ip.get("observedPanelLoadedShare") not in (None, ""):
        obs_panel_share = float(raw_post_ip["observedPanelLoadedShare"])
        if not math.isfinite(obs_panel_share) or not (0.0 < obs_panel_share <= 1.0):
            raise ValueError("postPerturbationAgo2Ip.observedPanelLoadedShare must be in (0.0, 1.0].")
        if denom_scope in {"all_sequenced_ago2_guides", "total_cellular_ago2"} and obs_panel_share < 1.0 - 1e-9:
            raise ValueError(
                f"postPerturbationAgo2Ip contradiction: observedPanelLoadedShare={obs_panel_share} (< 1.0) conflicts with "
                f"denominatorScope='{denom_scope}'. Use denominatorScope='targeted_partial_panel' for partial panels."
            )

    obs_exo_share: float | None = None
    if raw_post_ip.get("observedExogenousAddedShare") not in (None, ""):
        obs_exo_share = float(raw_post_ip["observedExogenousAddedShare"])
        if not math.isfinite(obs_exo_share) or not (0.0 <= obs_exo_share <= 1.0):
            raise ValueError("postPerturbationAgo2Ip.observedExogenousAddedShare must be in [0.0, 1.0].")

    raw_counts = raw_post_ip.get("guideCounts") if raw_post_ip.get("guideCounts") is not None else raw_post_ip.get("mirnaCounts")
    raw_csv = str(raw_post_ip.get("csvText") or "").strip()
    sample_col_b = str(raw_post_ip.get("sampleColumn") or "").strip() or None
    raw_obs_share = raw_post_ip.get("observedPerturbedLoadedShare")
    raw_obs_small_rna_share = raw_post_ip.get("observedPerturbedRawSmallRnaShare")
    raw_small_rna_pert_share_out: float | None = None
    raw_rep_tables = raw_post_ip.get("replicateGuideCounts")
    rep_agg_mode = parse_ago2_ip_replicate_aggregation_mode(raw_post_ip.get("replicateAggregationMode"))

    has_dict_counts = isinstance(raw_counts, dict) and bool(raw_counts)
    has_csv_counts = bool(raw_csv)
    has_rep_dict_list = isinstance(raw_rep_tables, list) and len(raw_rep_tables) >= 1
    if has_dict_counts and has_csv_counts:
        t_dict = _parse_ago2_ip_table_preserving_denominator(
            conn, raw_counts=raw_counts, replicate_aggregation_mode=rep_agg_mode
        )
        t_csv = _parse_ago2_ip_table_preserving_denominator(
            conn, raw_csv=raw_csv, replicate_aggregation_mode=rep_agg_mode, sample_column=sample_col_b
        )
        d_tot = t_dict["totalReads"]
        c_tot = t_csv["totalReads"]
        all_chk_k = set(t_dict["annotatedByGuide"]) | set(t_csv["annotatedByGuide"])
        un_diff = abs((t_dict["unannotatedReads"] / d_tot) - (t_csv["unannotatedReads"] / c_tot))
        if un_diff > 1e-4 or any(
            abs((t_dict["annotatedByGuide"].get(mk, 0.0) / d_tot) - (t_csv["annotatedByGuide"].get(mk, 0.0) / c_tot)) > 1e-4
            for mk in all_chk_k
        ):
            raise ValueError(
                "postPerturbationAgo2Ip contradiction: both guideCounts and csvText were provided with discordant compositions."
            )

    rep_se_by_guide: dict[str, float] | None = None
    rep_range_by_guide: dict[str, list[float]] | None = None
    parsed_reps: list[dict[str, Any]] | None = None
    if has_rep_dict_list:
        if len(raw_rep_tables) != rep_count:
            raise ValueError(
                f"postPerturbationAgo2Ip.replicateGuideCounts length ({len(raw_rep_tables)}) must equal replicateCount ({rep_count})."
            )
        parsed_reps = [
            _parse_ago2_ip_table_preserving_denominator(conn, raw_counts=rt, replicate_aggregation_mode="technical_pool")
            for rt in raw_rep_tables
        ]
        if len(parsed_reps) >= 2 and rep_agg_mode == "biological_replicates":
            all_rep_g = sorted({mk for pr in parsed_reps for mk in pr["panelMemberIds"]})
            rep_se_by_guide = {}
            rep_range_by_guide = {}
            for mk in all_rep_g:
                sv_l = [pr["annotatedByGuide"].get(mk, 0.0) / pr["totalReads"] for pr in parsed_reps]
                mu_s = math.fsum(sv_l) / len(sv_l)
                var_s = math.fsum((x - mu_s) ** 2 for x in sv_l) / max(1, len(sv_l) - 1)
                rep_se_by_guide[mk] = round(math.sqrt(var_s / len(sv_l)), 8)
                rep_range_by_guide[mk] = [round(min(sv_l), 8), round(max(sv_l), 8)]
            rep_uncertainty_status = "per_replicate_empirical_se_estimated"
        elif rep_agg_mode == "technical_pool":
            rep_uncertainty_status = "technical_pool_single_biological_sample_no_biological_variance"
        else:
            rep_uncertainty_status = "single_replicate_no_variance_estimate"
    elif rep_agg_mode == "technical_pool":
        rep_uncertainty_status = "technical_pool_single_biological_sample_no_biological_variance"
    elif rep_count == 1:
        rep_uncertainty_status = "single_replicate_no_variance_estimate"
    else:
        rep_uncertainty_status = "summary_counts_only_between_replicate_variance_unestimated"

    pi_b: dict[str, float] = {}
    obs_pert_share: float = 0.0
    measurement_mode = ""
    outside_panel_mass_unknown = False
    outside_panel_grid_compositions: dict[float, dict[str, float]] | None = None
    pert_set = set(perturbed_members)
    tot_base_all = math.fsum(max(0.0, float(v)) for v in base_weights.values() if float(v) > 0.0) or 1.0

    total_sequenced_reads: float | None = None
    annotated_guide_reads: float | None = None
    measured_panel_reads: float | None = None
    unannotated_guide_reads: float | None = None
    unannotated_loaded_share = 0.0
    outside_panel_loaded_share: float | None = None
    unannotated_labels: list[str] = []

    def _allocate_outside_panel(base_comp: dict[str, float], rem_share: float, outside_base_map: dict[str, float], outside_base_sum: float) -> dict[str, float]:
        out_c = dict(base_comp)
        if rem_share <= 1e-15:
            return out_c
        if outside_base_sum > 0.0:
            for m_out, w_out in outside_base_map.items():
                out_c[m_out] = out_c.get(m_out, 0.0) + rem_share * (w_out / outside_base_sum)
        else:
            # Even when baseline had no named outside-panel guides, preserve outside-panel loaded AGO2 mass!
            out_c[_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID] = out_c.get(_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID, 0.0) + rem_share
        return out_c

    parsed_lib_cols = 1
    per_lib_reads_list: list[float] | None = None
    if has_dict_counts or has_csv_counts or parsed_reps is not None:
        if has_dict_counts or has_csv_counts:
            tbl_parsed = _parse_ago2_ip_table_preserving_denominator(
                conn,
                raw_counts=raw_counts if has_dict_counts else None,
                raw_csv="" if has_dict_counts else raw_csv,
                replicate_aggregation_mode=rep_agg_mode,
                sample_column=None if has_dict_counts else sample_col_b,
            )
            parsed_lib_cols = int(tbl_parsed.get("parsedLibraryColumnCount") or 1)
            per_lib_reads_list = tbl_parsed.get("perLibraryTotalReads")
            if parsed_lib_cols >= 2 and rep_agg_mode == "biological_replicates":
                if rep_count > 1 and parsed_lib_cols != rep_count:
                    raise ValueError(
                        f"postPerturbationAgo2Ip multi-column CSV has {parsed_lib_cols} replicate columns, "
                        f"which conflicts with replicateCount={rep_count}."
                    )
                rep_count = parsed_lib_cols
                rep_se_by_guide = (
                    tbl_parsed.get("perReplicateShareSeAnnotatedDenom")
                    if (denom_scope == "annotated_mirna_guides" and tbl_parsed.get("perReplicateShareSeAnnotatedDenom") is not None)
                    else tbl_parsed.get("perReplicateShareSeTotalDenom")
                )
                rep_range_by_guide = (
                    tbl_parsed.get("perReplicateShareRangeAnnotatedDenom")
                    if (denom_scope == "annotated_mirna_guides" and tbl_parsed.get("perReplicateShareRangeAnnotatedDenom") is not None)
                    else tbl_parsed.get("perReplicateShareRangeTotalDenom")
                )
                rep_uncertainty_status = "per_replicate_empirical_se_estimated"
            elif rep_uncertainty_status == "summary_counts_only_between_replicate_variance_unestimated":
                warn_list.append(
                    f"AGO2-IP反復精度注記 [replicate_variance_unestimated]: replicateCount={rep_count} が指定されていますが、"
                    "反復別カウント (複数列CSVまたは replicateGuideCounts) が未入力のため集約組成として扱い、反復間標準誤差は未推定です。"
                )
        else:
            assert parsed_reps is not None
            parsed_lib_cols = len(parsed_reps)
            per_lib_reads_list = [round(float(pr["totalReads"]), 6) for pr in parsed_reps]
            p_ids_b = sorted({cm for pr in parsed_reps for cm in pr["panelMemberIds"]})
            u_ids_b = sorted({lb for pr in parsed_reps for lb in pr["unannotatedByLabel"]})
            tot_sum_b = math.fsum(float(pr["totalReads"]) for pr in parsed_reps)
            if parsed_lib_cols >= 2 and rep_agg_mode == "biological_replicates":
                m_depth_b = tot_sum_b / float(parsed_lib_cols)
                ann_b = {
                    cm: m_depth_b * (math.fsum(float(pr["annotatedByGuide"].get(cm, 0.0)) / float(pr["totalReads"]) for pr in parsed_reps) / float(parsed_lib_cols))
                    for cm in p_ids_b
                }
                una_b = {
                    lb: m_depth_b * (math.fsum(float(pr["unannotatedByLabel"].get(lb, 0.0)) / float(pr["totalReads"]) for pr in parsed_reps) / float(parsed_lib_cols))
                    for lb in u_ids_b
                }
            else:
                ann_b = {cm: math.fsum(float(pr["annotatedByGuide"].get(cm, 0.0)) for pr in parsed_reps) for cm in p_ids_b}
                una_b = {lb: math.fsum(float(pr["unannotatedByLabel"].get(lb, 0.0)) for pr in parsed_reps) for lb in u_ids_b}
            pos_a_b = {cm: v for cm, v in ann_b.items() if v > 0.0}
            pos_u_b = {lb: v for lb, v in una_b.items() if v > 0.0}
            ar_b = math.fsum(pos_a_b.values())
            ur_b = math.fsum(pos_u_b.values())
            tbl_parsed = {
                "panelMemberIds": p_ids_b,
                "zeroMeasuredPanelGuides": sorted(cm for cm in p_ids_b if ann_b.get(cm, 0.0) <= 0.0),
                "annotatedByGuide": ann_b,
                "positiveAnnotatedByGuide": pos_a_b,
                "unannotatedByLabel": pos_u_b,
                "annotatedReads": ar_b,
                "unannotatedReads": ur_b,
                "totalReads": ar_b + ur_b,
                "rawTotalSequencedReadsSum": tot_sum_b,
                "annotatedOnlyEqualWeightPi": None,
            }
        annot_map: dict[str, float] = tbl_parsed["positiveAnnotatedByGuide"]
        panel_member_ids_list: list[str] = list(tbl_parsed["panelMemberIds"])
        zero_panel_guides_list: list[str] = list(tbl_parsed["zeroMeasuredPanelGuides"])
        panel_member_set = set(panel_member_ids_list)
        unannot_map: dict[str, float] = tbl_parsed["unannotatedByLabel"]
        total_sequenced_reads = float(tbl_parsed["totalReads"])
        raw_total_seq_reads_b = float(tbl_parsed.get("rawTotalSequencedReadsSum") or total_sequenced_reads)
        annotated_guide_reads = float(tbl_parsed["annotatedReads"])
        measured_panel_reads = raw_total_seq_reads_b
        unannotated_guide_reads = float(tbl_parsed["unannotatedReads"])
        unannotated_labels = sorted(unannot_map.keys())

        if exposure_assay_type == "total_small_rna":
            raw_denom_sr = annotated_guide_reads if (denom_scope == "annotated_mirna_guides" and unannotated_guide_reads > 0.0) else total_sequenced_reads
            raw_small_rna_pert_share_out = math.fsum(annot_map.get(m, 0.0) for m in perturbed_members) / max(1e-12, raw_denom_sr)
            if raw_obs_small_rna_share not in (None, ""):
                chk_sr = float(raw_obs_small_rna_share)
                if abs(raw_small_rna_pert_share_out - chk_sr) > 1e-3:
                    raise ValueError(
                        f"postPerturbationAgo2Ip contradiction: count-derived raw small-RNA share ({raw_small_rna_pert_share_out:.6f}) "
                        f"disagrees with observedPerturbedRawSmallRnaShare ({chk_sr:.6f})."
                    )
            cal_annot_sr = _debiased_total_small_rna_to_ago2_weights(conn, annot_map)
            cal_annot_sum = math.fsum(v for v in cal_annot_sr.values() if v > 0.0)
            if denom_scope == "annotated_mirna_guides" and unannotated_guide_reads > 0.0:
                if cal_annot_sum <= 0.0:
                    raise ValueError(
                        "postPerturbationAgo2Ip with denominatorScope='annotated_mirna_guides' has 0 annotated guide reads."
                    )
                panel_pi = {cm: (val / cal_annot_sum) for cm, val in sorted(cal_annot_sr.items()) if val > 0.0}
            else:
                cal_unannot_sr = (0.85 * math.pow(unannotated_guide_reads, 0.72)) if unannotated_guide_reads > 0.0 else 0.0
                cal_tot_sr = max(1e-12, cal_annot_sum + cal_unannot_sr)
                panel_pi = {cm: (val / cal_tot_sr) for cm, val in sorted(cal_annot_sr.items()) if val > 0.0}
                if cal_unannot_sr > 0.0:
                    panel_pi[_ec.INERT_UNANNOTATED_AGO2_IP_ID] = cal_unannot_sr / cal_tot_sr
        elif denom_scope == "annotated_mirna_guides" and unannotated_guide_reads > 0.0:
            if annotated_guide_reads <= 0.0:
                raise ValueError(
                    "postPerturbationAgo2Ip with denominatorScope='annotated_mirna_guides' has 0 annotated guide reads."
                )
            warn_list.append(
                f"AGO2-IP未登録ガイド除外注記 [annotated_denominator_selected]: 未登録ガイド {len(unannotated_labels)}種 "
                f"({unannotated_guide_reads:g}/{total_sequenced_reads:g} reads) が含まれています。denominatorScope='annotated_mirna_guides' "
                "が指定されたため注釈済みガイド内組成を用いましたが、全装填AGO2を分母とする場合は 'all_sequenced_ago2_guides' を使用してください。"
            )
            panel_denom = annotated_guide_reads
            ann_eq_pi_b = tbl_parsed.get("annotatedOnlyEqualWeightPi")
            if isinstance(ann_eq_pi_b, dict) and ann_eq_pi_b:
                panel_pi: dict[str, float] = dict(ann_eq_pi_b)
            else:
                panel_pi = {cm: (val / panel_denom) for cm, val in sorted(annot_map.items()) if val > 0.0}
        else:
            panel_denom = total_sequenced_reads
            panel_pi = {cm: (val / panel_denom) for cm, val in sorted(annot_map.items()) if val > 0.0}
            if unannotated_guide_reads > 0.0:
                un_sh_in_panel = unannotated_guide_reads / panel_denom
                panel_pi[_ec.INERT_UNANNOTATED_AGO2_IP_ID] = un_sh_in_panel
                warn_list.append(
                    f"AGO2-IP未同定ガイド質量保持 [unannotated_ago2_ip_mass_retained]: 未登録ガイド {len(unannotated_labels)}種 "
                    f"({unannotated_guide_reads:g}/{total_sequenced_reads:g} reads, パネル内 {un_sh_in_panel * 100.0:.2f}%) を "
                    "測定分母から除外せず、不活性装填AGO2質量として保存しました。"
                )

        # Panel membership (`panel_member_set`) is strictly independent of count value (`0.0` vs `> 0.0`):
        # a panel guide measured at `0` receives `0.0` outside-panel mass!
        outside_base_map = {
            m: max(0.0, float(v))
            for m, v in base_weights.items()
            if m not in panel_member_set and float(v) > 0.0
        }
        outside_base_sum = math.fsum(outside_base_map.values())

        if denom_scope == "targeted_partial_panel" or obs_panel_share is not None:
            if obs_panel_share is not None:
                rem_s = max(0.0, 1.0 - obs_panel_share)
                outside_panel_loaded_share = rem_s
                scaled_panel = {m: obs_panel_share * p for m, p in panel_pi.items()}
                pi_b = _allocate_outside_panel(scaled_panel, rem_s, outside_base_map, outside_base_sum)
            else:
                outside_panel_mass_unknown = True
                s_nom = (
                    min(0.95, max(0.05, 1.0 - (outside_base_sum / tot_base_all)))
                    if outside_base_sum > 0.0
                    else 0.50
                )
                outside_panel_loaded_share = 1.0 - s_nom
                pi_b = _allocate_outside_panel(
                    {m: s_nom * p for m, p in panel_pi.items()},
                    1.0 - s_nom,
                    outside_base_map,
                    outside_base_sum,
                )
                outside_panel_grid_compositions = {}
                for s_grid in sorted({0.05, 0.25, 0.50, 0.75, 0.95, round(s_nom, 6)}):
                    outside_panel_grid_compositions[s_grid] = _allocate_outside_panel(
                        {m: s_grid * p for m, p in panel_pi.items()},
                        1.0 - s_grid,
                        outside_base_map,
                        outside_base_sum,
                    )
                warn_list.append(
                    "部分パネルAGO2-IP未同定質量注意 [partial_panel_outside_mass_unknown]: denominatorScope='targeted_partial_panel' で "
                    "observedPanelLoadedShare が未指定のため、パネル外の装填AGO2質量を未知量として保持し、"
                    "許容パネルシェア範囲 [0.05, 0.95] の境界を評価しました。"
                )
        else:
            pi_b = dict(panel_pi)
            outside_panel_loaded_share = 0.0

        unannotated_loaded_share = float(pi_b.get(_ec.INERT_UNANNOTATED_AGO2_IP_ID, 0.0))
        obs_pert_share = math.fsum(pi_b.get(m, 0.0) for m in perturbed_members)
        if raw_obs_share not in (None, ""):
            explicit_s_chk = float(raw_obs_share)
            if outside_panel_mass_unknown:
                raise ValueError(
                    "postPerturbationAgo2Ip contradiction: observedPerturbedLoadedShare cannot be asserted simultaneously "
                    "with an uncalibrated partial panel (specify observedPanelLoadedShare instead)."
                )
            if abs(obs_pert_share - explicit_s_chk) > 1e-3:
                raise ValueError(
                    f"postPerturbationAgo2Ip contradiction: count-derived perturbed share ({obs_pert_share:.6f}) "
                    f"disagrees with observedPerturbedLoadedShare ({explicit_s_chk:.6f})."
                )
        measurement_mode = (
            "empirical_post_total_small_rna_calibrated_to_ago2"
            if exposure_assay_type == "total_small_rna"
            else (
                "empirical_post_ago2_ip_guide_profile"
                if (has_dict_counts or parsed_reps is not None)
                else "empirical_post_ago2_ip_csv_profile"
            )
        )
        if obs_panel_share is not None and rep_se_by_guide is not None:
            rep_se_by_guide = {mk: round(obs_panel_share * sv, 8) for mk, sv in rep_se_by_guide.items()}
        if obs_panel_share is not None and rep_range_by_guide is not None:
            rep_range_by_guide = {
                mk: [round(obs_panel_share * rv[0], 8), round(obs_panel_share * rv[1], 8)]
                for mk, rv in rep_range_by_guide.items()
            }
    elif raw_obs_share not in (None, "") or (exposure_assay_type == "total_small_rna" and raw_obs_small_rna_share not in (None, "")):
        if exposure_assay_type == "total_small_rna" and (raw_obs_small_rna_share not in (None, "") or raw_obs_share not in (None, "")):
            raw_sr_v = float(raw_obs_small_rna_share if raw_obs_small_rna_share not in (None, "") else raw_obs_share)
            if not math.isfinite(raw_sr_v) or not (0.0 <= raw_sr_v < 1.0):
                raise ValueError("postPerturbationAgo2Ip raw small-RNA perturbed share must be in [0.0, 1.0).")
            raw_small_rna_pert_share_out = raw_sr_v
            row_sq = conn.execute("SELECT sequence FROM mirna_catalog WHERE canonical_name=?", (canonical,)).fetchone()
            seq_c = "".join(ch for ch in str((row_sq[0] if row_sq else "") or "").upper().replace("T", "U") if ch in {"A", "U", "G", "C"})
            p_open_c = _cached_guide_turner_single_strand_openness(seq_c)
            lam_c = AGO2_5P_NT_AFFINITY.get(seq_c[:1] if seq_c else "U", 0.85)
            # Map scalar raw total small-RNA share against de-biased endogenous baseline (`5'`-nt * `C_debiased^0.72`)
            endo_cal_sum = max(1e-12, math.fsum(max(0.0, float(v)) for m, v in base_weights.items() if m not in pert_set and float(v) > 0.0))
            eff_endo_raw_ref = math.pow(endo_cal_sum / 0.90, 1.0 / 0.72)
            deb_pert_raw = eff_endo_raw_ref * (raw_sr_v / max(1e-6, 1.0 - raw_sr_v)) * (0.65 / p_open_c)
            cal_pert_w = lam_c * math.pow(max(0.0, deb_pert_raw), 0.72) if deb_pert_raw > 0.0 else 0.0
            obs_pert_share = cal_pert_w / (cal_pert_w + endo_cal_sum) if (cal_pert_w + endo_cal_sum) > 0.0 else 0.0
        else:
            obs_pert_share = float(raw_obs_share)
        if not math.isfinite(obs_pert_share) or not (0.0 <= obs_pert_share < 1.0):
            raise ValueError("postPerturbationAgo2Ip.observedPerturbedLoadedShare must be in [0.0, 1.0).")
        pert_base_sum = math.fsum(max(0.0, float(base_weights.get(m, 0.0))) for m in perturbed_members)
        unpert_base_map = {
            m: max(0.0, float(v))
            for m, v in base_weights.items()
            if m not in pert_set and float(v) > 0.0
        }
        unpert_base_sum = math.fsum(unpert_base_map.values())
        if obs_pert_share < 1.0 - 1e-12 and unpert_base_sum <= 0.0:
            # Preserve `(1 - obs_pert_share)` in explicit outside/unannotated AGO2 mass if no other baseline guide is named
            unpert_base_map = {_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID: 1.0}
            unpert_base_sum = 1.0
        pi_b = {}
        if obs_pert_share > 1e-15:
            if pert_base_sum > 0.0:
                for pm in perturbed_members:
                    pw = max(0.0, float(base_weights.get(pm, 0.0)))
                    if pw > 0.0:
                        pi_b[pm] = obs_pert_share * (pw / pert_base_sum)
            else:
                pi_b[canonical] = obs_pert_share
        rem_other = max(0.0, 1.0 - obs_pert_share)
        if rem_other > 1e-15 and unpert_base_sum > 0.0:
            for m_o, w_o in unpert_base_map.items():
                pi_b[m_o] = rem_other * (w_o / unpert_base_sum)
        outside_panel_loaded_share = float(pi_b.get(_ec.INERT_OUTSIDE_PANEL_AGO2_IP_ID, 0.0))
        measurement_mode = (
            "empirical_post_total_small_rna_share_calibrated_to_ago2"
            if exposure_assay_type == "total_small_rna"
            else "empirical_post_ago2_ip_perturbed_share"
        )
    else:
        raise ValueError(
            "postPerturbationAgo2Ip requires either guideCounts (or csvText) or observedPerturbedLoadedShare."
        )

    all_m_keys = sorted(set(base_weights) | set(pi_b))
    override_weights = {m: tot_base_all * pi_b.get(m, 0.0) for m in all_m_keys}

    if baseline_input_type != "ago2_ip":
        warn_list.append(
            f"AGO2-IP測定段階注意: 処置後はAGO2-IP実測 ({sample_id}) が指定されましたが、"
            f"基準状態 inputType は '{baseline_input_type}' です。厳密な前後比較には基準側も 'ago2_ip' で揃えることを推奨します。"
        )

    unloaded_duplex_confounding: dict[str, Any] | None = None
    if exposure_assay_type == "total_small_rna":
        # P1-2: Explicit non-identifiability audit for vesicular / endosomal unloaded synthetic duplex excess
        # (`Thomson et al., Nucleic Acids Res. 2013`: 50%-95% of post-transfection total small-RNA is non-RISC duplex)
        raw_ref_sh = float(raw_small_rna_pert_share_out) if raw_small_rna_pert_share_out is not None else float(obs_pert_share)
        odds_loaded = max(0.0, float(obs_pert_share)) / max(1e-9, 1.0 - min(0.999999, float(obs_pert_share)))
        # Sensitivity over endosomal/vesicular sequestration fraction `phi_vesicle in [0.50, 0.95]` under `w^0.72` chaperone scaling
        sh_phi95 = (odds_loaded * math.pow(0.05 / 0.50, 0.72)) / (1.0 + odds_loaded * math.pow(0.05 / 0.50, 0.72))
        sh_phi50 = (odds_loaded * math.pow(0.50 / 0.15, 0.72)) / (1.0 + odds_loaded * math.pow(0.50 / 0.15, 0.72))
        # HSC70/HSP90 chaperone-mediated RISC loading Michaelis-Menten saturation ceiling (`S_max = 0.65`)
        mm_km_odds = 0.35
        mm_sat_ceiling = 0.65 * (odds_loaded / (mm_km_odds + odds_loaded)) if odds_loaded > 0.0 else 0.0
        unloaded_duplex_confounding = {
            "vesicleSequestrationFractionRange": [0.50, 0.95],
            "effectiveLoadedAgo2ShareInterval": [round(min(sh_phi95, obs_pert_share), 6), round(min(0.95, max(sh_phi50, obs_pert_share)), 6)],
            "chaperoneMichaelisMentenSaturatedShare": round(mm_sat_ceiling, 6),
            "rawTotalSmallRnaShare": round(raw_ref_sh, 6),
            "identifiabilityNote": (
                "Total cellular small-RNA-seq after synthetic mimic transfection mixes active AGO2-loaded guide with "
                "endosomal/vesicular and cytoplasmic free unloaded duplexes (Thomson et al., NAR 2013); direct AGO2-IP/RIP "
                "is required for point-identified loaded RISC share."
            ),
        }
        if raw_ref_sh >= 0.25:
            warn_list.append(
                f"全細胞小分子RNA未装填ミミック混入注意 [total_small_rna_unloaded_duplex_confounding]: "
                f"total_small_rna 生リード占有率 ({raw_ref_sh * 100.0:.1f}%) には小胞隔離・未装填二本鎖ミミックが混入し得るため、"
                f"実効AGO2装填率の感度区間 [{unloaded_duplex_confounding['effectiveLoadedAgo2ShareInterval'][0] * 100.0:.1f}%, "
                f"{unloaded_duplex_confounding['effectiveLoadedAgo2ShareInterval'][1] * 100.0:.1f}%] を記録しました。"
            )

    ident_tier = (
        "direct_ago2_ip_oracle"
        if exposure_assay_type == "ago2_ip_rip"
        else ("indirect_total_small_rna_vesicle_confounded" if exposure_assay_type == "total_small_rna" else "nominal_assumed_prior")
    )

    prov = {
        "sampleId": sample_id,
        "replicateCount": rep_count,
        "replicateAggregationMode": rep_agg_mode,
        "parsedLibraryColumnCount": parsed_lib_cols,
        "perLibraryTotalReads": per_lib_reads_list,
        "replicateUncertaintyStatus": rep_uncertainty_status,
        "perReplicateShareSeByGuide": rep_se_by_guide,
        "perReplicateShareRangeByGuide": rep_range_by_guide,
        "denominatorScope": denom_scope,
        "exposureAssayType": exposure_assay_type,
        "exposureIdentifiabilityTier": ident_tier,
        "unloadedDuplexConfoundingInterval": unloaded_duplex_confounding,
        "measurementMode": measurement_mode,
        "baselineInputType": baseline_input_type,
        "baselineMatchedAgo2Ip": bool(baseline_input_type == "ago2_ip"),
        "totalSequencedReads": round(measured_panel_reads if measured_panel_reads is not None else (total_sequenced_reads or 0.0), 6) if total_sequenced_reads is not None else None,
        "annotatedGuideReads": round(annotated_guide_reads, 6) if annotated_guide_reads is not None else None,
        "measuredPanelReads": round(measured_panel_reads, 6) if measured_panel_reads is not None else None,
        "panelMemberIds": panel_member_ids_list if (has_dict_counts or has_csv_counts or parsed_reps is not None) else sorted(perturbed_members),
        "zeroMeasuredPanelGuides": zero_panel_guides_list if (has_dict_counts or has_csv_counts or parsed_reps is not None) else [],
        "unannotatedGuideReads": round(unannotated_guide_reads, 6) if unannotated_guide_reads is not None else None,
        "unannotatedGuideNames": unannotated_labels,
        "qcExcludedArtifactReads": round(float(tbl_parsed.get("qcExcludedArtifactReads") or 0.0), 6) if (has_dict_counts or has_csv_counts or parsed_reps is not None) else 0.0,
        "qcExcludedArtifactNames": sorted((tbl_parsed.get("qcExcludedArtifactByLabel") or {}).keys()) if (has_dict_counts or has_csv_counts or parsed_reps is not None) else [],
        "unannotatedLoadedShare": round(unannotated_loaded_share, 6),
        "outsidePanelLoadedShare": round(outside_panel_loaded_share, 6) if outside_panel_loaded_share is not None else None,
        "unknownMassTargetBindingMode": "inert_ago2_slot_holder_with_sensitivity_bounds",
        "observedPerturbedLoadedShare": round(obs_pert_share, 6),
        "rawSmallRnaPerturbedShare": round(raw_small_rna_pert_share_out, 6) if raw_small_rna_pert_share_out is not None else None,
        "observedPanelLoadedShare": round(obs_panel_share, 6) if obs_panel_share is not None else None,
        "outsidePanelMassUnknown": outside_panel_mass_unknown,
        "observedExogenousAddedShare": round(obs_exo_share, 6) if obs_exo_share is not None else None,
        "observedCellularAgo2OccupancyFraction": round(obs_cell_occ, 6) if obs_cell_occ is not None else None,
    }
    return {
        "measured": True,
        "provenance": prov,
        "override_weights": override_weights,
        "composition_by_mirna": {m: pi_b.get(m, 0.0) for m in all_m_keys},
        "observed_cellular_occupancy": obs_cell_occ,
        "outside_panel_mass_unknown": outside_panel_mass_unknown,
        "outside_panel_grid_compositions": outside_panel_grid_compositions,
        "warnings": warn_list,
    }


def _reclassify_and_rebuild_perturbation_tables(
    data_b_rows: list[dict[str, Any]],
    *,
    direct_target_genes: set[str],
    direction_of_perturbation: str,
    active_tf_drivers: list[dict[str, Any]],
    recompute_mechanism_from_channels: bool = False,
    attribution_unidentifiable: bool = False,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    """Synchronize `mechanism_class`, candidate tables (`1.5x`/`2.0x`), and `validationRecommendations` from final `data_b_rows`."""
    if recompute_mechanism_from_channels:
        for row in data_b_rows:
            if float(row.get("dataA_tpm", 0.0)) <= 0.0:
                continue
            g = str(row["Gene_Symbol"])
            row_dir = str(row.get("direction") or "unchanged")
            is_direct = g in direct_target_genes
            p_lfc = float(row.get("primary_ago2_log2fc", 0.0) or 0.0)
            c_lfc = float(row.get("tf_cascade_log2fc", 0.0) or 0.0)
            pert_lfc = float(row.get("perturbed_mirna_log2fc", 0.0) or 0.0)
            sib_lfc = float(row.get("sibling_family_log2fc", 0.0) or 0.0)
            other_lfc = float(row.get("other_mirnas_log2fc", 0.0) or 0.0)
            if attribution_unidentifiable or abs(float(row.get("attribution_reconstruction_error_log2fc") or 0.0)) > 1e-8:
                mech = "indeterminate_attribution_reconstruction"
                for key in (
                    "perturbed_mirna_log2fc", "endogenous_displacement_log2fc",
                    "sibling_family_log2fc", "other_mirnas_log2fc", "nonlinear_interaction_log2fc",
                ):
                    row[key] = None
            elif row_dir == "unchanged":
                mech = "unchanged"
            elif abs(c_lfc) > abs(p_lfc) and abs(c_lfc) >= 0.02:
                mech = "secondary_tf_cascade"
            elif row_dir == "down":
                if is_direct and pert_lfc < -1e-6 and abs(pert_lfc) >= abs(sib_lfc + other_lfc) - 1e-9:
                    mech = (
                        "competitive_steric_site_unmasking"
                        if direction_of_perturbation == "down"
                        else "direct_ago2_repression"
                    )
                elif sib_lfc < -1e-6 and abs(sib_lfc) >= abs(other_lfc) - 1e-9:
                    mech = "sibling_family_compensation"
                elif (sib_lfc + other_lfc) < -1e-6:
                    mech = "freed_ago2_redistribution"
                elif abs(c_lfc) > 0:
                    mech = "secondary_tf_cascade"
                else:
                    mech = (
                        ("competitive_steric_site_unmasking" if direction_of_perturbation == "down" else "direct_ago2_repression")
                        if (is_direct and pert_lfc < -1e-9)
                        else "freed_ago2_redistribution"
                    )
            else:
                nonlin_lfc_r = float(row.get("nonlinear_interaction_log2fc", 0.0) or 0.0)
                if is_direct and direction_of_perturbation == "up" and (pert_lfc > 1e-6 or (sib_lfc + other_lfc + nonlin_lfc_r) > 1e-6):
                    mech = "competitive_steric_site_displacement"
                elif is_direct and pert_lfc > 1e-6 and abs(pert_lfc) >= abs(sib_lfc + other_lfc) - 1e-9:
                    mech = "direct_ago2_derepression"
                elif (sib_lfc + other_lfc) > 1e-6:
                    mech = "ago2_competition_derepression"
                elif abs(c_lfc) > 0:
                    mech = "secondary_tf_cascade"
                else:
                    mech = "direct_ago2_derepression" if (is_direct and pert_lfc > 1e-9) else "ago2_competition_derepression"
            row["mechanism_class"] = mech

    cand_keys = (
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
    )
    changed_1_5x_new: list[dict[str, Any]] = []
    changed_2_0x_new: list[dict[str, Any]] = []
    for row in data_b_rows:
        if float(row.get("dataA_tpm", 0.0)) <= 0.0 or str(row.get("direction")) == "unchanged":
            continue
        fv_raw = row.get("fold_change", 1.0)
        fv = math.inf if fv_raw == "inf" else float(fv_raw)
        if fv >= 1.5 - 1e-12:
            c_ent = {k: row.get(k) for k in cand_keys}
            changed_1_5x_new.append(c_ent)
            if fv >= 2.0 - 1e-12:
                changed_2_0x_new.append(dict(c_ent))

    sort_key = lambda item: (
        -(round(float(item["fold_change"]), 6) if item["fold_change"] != "inf" else math.inf),
        -abs(int(item["matched_molecules_dataB"] or 0) - int(item["matched_molecules_dataA"] or 0)),
        -max(float(item["dataA_tpm"] or 0.0), float(item["dataB_tpm"] or 0.0)),
        str(item["Gene_Symbol"]),
    )
    changed_1_5x_new.sort(key=sort_key)
    changed_2_0x_new.sort(key=sort_key)

    expected_primary_mech = (
        "direct_ago2_repression" if direction_of_perturbation == "up" else "direct_ago2_derepression"
    )
    expressed_rows = [r for r in data_b_rows if float(r.get("dataA_tpm", 0.0)) > 0.0]
    reporter_cands = [
        r
        for r in expressed_rows
        if r["mechanism_class"] == expected_primary_mech
        and float(r["dataA_tpm"]) >= 10.0
        and r["fold_change"] != "inf"
        and float(r["fold_change"]) >= 1.25
    ]
    reporter_cands.sort(key=lambda r: (-float(r["fold_change"]), -float(r["dataA_tpm"]), str(r["Gene_Symbol"])))

    driver_cands = [
        r
        for r in expressed_rows
        if r["gene_role"] == "TF_Regulator"
        and r["direction"] != "unchanged"
        and r["fold_change"] != "inf"
        and float(r["fold_change"]) >= 1.15
    ]
    driver_cands.sort(
        key=lambda r: (
            0 if str(r["Gene_Symbol"]) in direct_target_genes else 1,
            -float(r["fold_change"]),
            str(r["Gene_Symbol"]),
        )
    )

    saturated_cautions = [
        r
        for r in expressed_rows
        if str(r["Gene_Symbol"]) in direct_target_genes
        and (float(r["baseline_saturation_pct"]) >= 45.0 or float(r["correction_R"]) >= 1.75)
        and float(r["dataA_tpm"]) >= 5.0
    ]
    saturated_cautions.sort(key=lambda r: (-float(r["correction_R"]), -float(r["baseline_saturation_pct"])))

    comp_monitors = [
        r
        for r in expressed_rows
        if r["mechanism_class"] in {"ago2_competition_derepression", "freed_ago2_redistribution", "sibling_family_compensation"}
        and float(r["dataA_tpm"]) >= 10.0
        and r["fold_change"] != "inf"
        and float(r["fold_change"]) >= 1.25
    ]
    comp_monitors.sort(key=lambda r: (-float(r["fold_change"]), -float(r["dataA_tpm"])))

    def _compact_card(r: dict[str, Any], note: str) -> dict[str, Any]:
        return {
            "Gene_Symbol": r["Gene_Symbol"],
            "direction": r["direction"],
            "fold_change": r["fold_change"],
            "dataA_tpm": round(float(r["dataA_tpm"]), 2),
            "correction_R": round(float(r["correction_R"]), 3),
            "baseline_saturation_pct": r["baseline_saturation_pct"],
            "repression_headroom_fold": r["repression_headroom_fold"],
            "perturbed_mirna_log2fc": r["perturbed_mirna_log2fc"],
            "sibling_family_log2fc": r["sibling_family_log2fc"],
            "other_mirnas_log2fc": r["other_mirnas_log2fc"],
            "nonlinear_interaction_log2fc": r.get("nonlinear_interaction_log2fc", 0.0),
            "tf_cascade_log2fc": r["tf_cascade_log2fc"],
            "delta_bound_ago2_perturbed": r.get("delta_bound_ago2_perturbed", 0.0),
            "delta_bound_ago2_other": r.get("delta_bound_ago2_other", 0.0),
            "representative_transcript_id": r["representative_transcript_id"],
            "target_site_types": r["target_site_types"],
            "mechanism_class": r["mechanism_class"],
            "gene_role": r["gene_role"],
            "assayNote": note,
        }

    recommendations = {
        "reporterPositiveControls": [
            _compact_card(
                r,
                "3'UTR野生型/シード変異ルシフェラーゼ・AGO2-RIP推奨コントロール（操作miRNA自身の結合増減が支配的）",
            )
            for r in reporter_cands[:4]
        ],
        "phenotypeDriverCandidates": [
            _compact_card(
                r,
                "表現型ドライバー候補（転写因子・マスター制御因子；摂動RNA-seq/RT-qPCR＋機能レスキュー向け）",
            )
            for r in driver_cands[:5]
        ],
        "saturatedCautionTargets": [
            _compact_card(
                r,
                f"Control時点で既に高飽和 (R={float(r['correction_R']):.2f}x, 占有{r['baseline_saturation_pct']}%) — Mimic追加よりLNA阻害/KOで大変動",
            )
            for r in saturated_cautions[:4]
        ],
        "competitionOffTargetMonitors": [
            _compact_card(
                r,
                "Ago2競合/再配分モニター遺伝子（摂動RNA-seq/RT-qPCRで非標的RISCシフトを監視）",
            )
            for r in comp_monitors[:4]
        ],
        "activeTfDrivers": active_tf_drivers,
        "validationAssayGuidance": {
            "directBindingProof": "AGO2-CLIP / RIP-qPCR or WT vs seed-mutant 3'UTR luciferase reporter (verifies physical MRE causality)",
            "steadyStateAbundanceProof": "Perturbation RNA-seq or RT-qPCR / Western blot (measures net primary + competition + TF steady-state shift)",
        },
    }
    return changed_1_5x_new, changed_2_0x_new, recommendations
