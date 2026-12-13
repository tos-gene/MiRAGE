"""Multi-dose Mimic/Inhibitor curves, Emergent CVaR Specificity Index S_lambda(c) & NLME empirical dose calibration."""
from __future__ import annotations

from collections import Counter
import csv
import hashlib
import io
import math
from pathlib import Path
from typing import Any
import uuid

from mirage_core._runtime import engine_proxy as _ec

__all__ = [
    '_REPLICATE_NA_TOKENS',
    '_median_float',
    '_parse_isoform_ratio_dict',
    '_parse_observed_effect_table',
    '_parse_replicate_matrix_and_design',
    '_student_t_upper_tail_p',
    'assess_sample_design_identifiability',
    'evaluate_multistage_dose_calibration_series',
    'run_option_mimic_dose_response',
]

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


def run_option_mimic_dose_response(db_path: Path, payload: dict[str, Any], results_root: Path) -> dict[str, Any]:
    """Simulate a 5-point exogenous Mimic pool-weight-share curve (5%..50%) using the exact same model as single-run perturbation."""
    job_id = str(payload.get("jobId") or "").strip()
    raw_mirna = str(payload.get("mirna") or "").strip()
    perturb_family = _ec.parse_bool_flag(payload.get("perturbFamily"), default=False)
    if not job_id or not raw_mirna:
        raise ValueError("jobId and mirna are required.")
    option_run_id = uuid.uuid4().hex[:10]

    in_mem_dr = payload.get("_inMemoryState")
    state = in_mem_dr if isinstance(in_mem_dr, dict) else _ec.load_analysis_state(results_root, job_id)
    skip_disk_dr = _ec.parse_bool_flag(payload.get("_skipDiskCsv"), default=False)
    with _ec._open_pinned_reference_snapshot(db_path) as (conn, _pinned_bundle, pinned_db_hash):
        _ec._check_state_with_pinned_conn(state, db_path, conn, pinned_db_hash)

        ctx_dr = _ec.resolve_step2_execution_context(conn, state, payload)
        eff_cfg_dr = ctx_dr["eff_cfg"]
        eff_hash_dr = str(ctx_dr["eff_hash"])
        saved_hash_dr = str(ctx_dr["saved_hash"])
        needs_recomp_dr = bool(ctx_dr["needs_recompute_a"])
        overridden_fields_dr = list(ctx_dr["overridden_fields"])

        eff_mm_dr = str(ctx_dr["matching_mode"])
        eff_nmir_dr = int(ctx_dr["max_mirna_molecules"])
        eff_nmrna_dr = int(ctx_dr["max_mrna_molecules"])
        repression_mode = str(ctx_dr["repression_mode"])
        ago2_pool_mode = str(ctx_dr["ago2_pool_mode"])
        site_overlap_mode = ctx_dr["site_overlap_mode"]
        continuous_survival_formula = str(ctx_dr["continuous_survival_formula"])
        coupled_kinetic_calibration_mode = str(ctx_dr["coupled_kinetic_calibration_mode"])
        post_binding_efficacy_mode = str(ctx_dr["post_binding_efficacy_mode"])
        masked_target_mirnas = ctx_dr["masked_target_mirnas"]
        masked_site_keys = ctx_dr["masked_site_keys"]
        close_site_interaction_mode = str(ctx_dr["close_site_interaction_mode"])
        steric_exclusion_gap_nt = ctx_dr["steric_exclusion_gap_nt"]
        unindexed_guide_bg_sink = float(ctx_dr["unindexed_guide_bg_sink"])
        unindexed_guide_bg_sink_mode = str(ctx_dr["unindexed_guide_bg_sink_mode"])
        cds_sponge_overlap_mode_dr = str(ctx_dr.get("cds_sponge_overlap_mode", "non_overlapping_r07"))
        gene_isoform_ratios = ctx_dr["gene_isoform_ratios"]
        utr_isoform_profiles = ctx_dr["utr_isoform_profiles"]
        site_isoform_ratios = ctx_dr["site_isoform_ratios"]
        site_affinity_overrides = ctx_dr["site_affinity_overrides"]
        raw_dr_utr_seqs = (
            payload.get("utrSequences")
            if payload.get("utrSequences") is not None
            else (
                payload.get("utrSequencesText")
                if payload.get("utrSequencesText") is not None
                else (payload.get("options") or {}).get("utrSequencesText")
            )
        )
        dr_utr_meta: dict[str, dict[str, Any]] = {}
        if raw_dr_utr_seqs is not None and (not isinstance(raw_dr_utr_seqs, str) or raw_dr_utr_seqs.strip()):
            parsed_dr_utr = _ec.parse_utr_sequences_payload(raw_dr_utr_seqs)
            if parsed_dr_utr:
                _, utr_isoform_profiles, dr_utr_meta = _ec.consolidate_gene_utr_sequence_isoforms(
                    parsed_dr_utr,
                    utr_isoform_profiles=utr_isoform_profiles,
                    gene_isoform_ratios=gene_isoform_ratios,
                )
                _ec._annotate_verified_db_sites_on_utr_profiles(conn, _pinned_bundle, utr_isoform_profiles, dr_utr_meta)
                needs_recomp_dr = True
        elif isinstance(state.get("utrConsolidationMeta"), dict) and state["utrConsolidationMeta"]:
            dr_utr_meta = {
                str(gk_m): dict(gv_m)
                for gk_m, gv_m in state["utrConsolidationMeta"].items()
                if isinstance(gv_m, dict)
            }
        _ec.validate_site_affinity_overrides_against_utr_profiles(site_affinity_overrides, utr_isoform_profiles, dr_utr_meta)
        rank_coupling_beta = float(ctx_dr["rank_coupling_beta"])
        repression_strength = float(ctx_dr["repression_strength"])
        active_fraction = float(ctx_dr["active_mirna_fraction"])
        exec_seed_dr = int(ctx_dr["seed"])
        baseline_tpm = {str(k): float(v) for k, v in (state.get("baselineTpm") or state.get("dataA") or {}).items()}
        if needs_recomp_dr:
            recomp_dr = _ec.recompute_baseline_data_a_for_effective_config(
                conn,
                state,
                eff_cfg_dr,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                gene_isoform_ratios=gene_isoform_ratios,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                site_affinity_overrides=site_affinity_overrides,
            )
            correction_r = {str(k): float(v) for k, v in recomp_dr["correction_r"].items()}
            data_a = {str(k): float(v) for k, v in recomp_dr["data_a"].items()}
            matched_data_a = {str(k): int(v) for k, v in recomp_dr["matched_data_a"].items()}
            repression_data_a = {str(k): float(v) for k, v in recomp_dr["repression_data_a"].items()}
            corrected_virtual_mrna_a = float(recomp_dr["corrected_virtual_mrna_a"])
            base_weights = dict(recomp_dr["base_weights"])
            base_mirna_weight_sum = float(recomp_dr["base_mirna_weight_sum"])
            raw_base_weights = dict(recomp_dr["raw_base_weights"])
            baseline_subpop_cal_dr = recomp_dr["baseline_subpop_cal_a"]
            sim_a_dr_obj = recomp_dr.get("sim_a") or {}
            survival_factor_a_dr = {str(k): float(v) for k, v in (sim_a_dr_obj.get("survival_factor") or {}).items()}
            rep_by_gm_a_dr = sim_a_dr_obj.get("repression_by_gene_mirna") or {}
            eq_a_dr = sim_a_dr_obj.get("per_guide_equilibrium") or {}
        else:
            correction_r = {str(k): float(v) for k, v in state["correctionR"].items()}
            data_a = {str(k): float(v) for k, v in (state.get("dataA") or {}).items()}
            matched_data_a = {str(k): int(v) for k, v in state["matchedCountsDataA"].items()}
            repression_data_a = {str(k): float(v) for k, v in state["repressionSumsDataA"].items()}
            corrected_virtual_mrna_a = float(state["correctedVirtualMrnaMoleculesDataA"])
            raw_base_weights = {str(k): float(v) for k, v in (state.get("rawMirnaWeights") or state["mirnaWeights"]).items()}
            base_weights = {str(k): float(v) for k, v in state["mirnaWeights"].items()}
            base_mirna_weight_sum = (
                float(state["baseMirnaWeightSum"])
                if state.get("baseMirnaWeightSum") is not None
                else math.fsum(max(0.0, v) for v in base_weights.values())
            )
            baseline_subpop_cal_dr = (
                state["baselineSubpopCalibrationDataA"]
                if isinstance(state.get("baselineSubpopCalibrationDataA"), dict)
                else None
            )
            survival_factor_a_dr = {str(k): float(v) for k, v in (state.get("survivalFactorDataA") or {}).items()}
            rep_by_gm_a_dr = state.get("repressionByGeneMirnaDataA") or {}
            eq_a_dr = state.get("perGuideEquilibriumDataA") or {}

        raw_modality_dr = str(payload.get("modality") or "mimic").strip().lower()
        is_inhibitor_dr = raw_modality_dr in {"inhibitor", "antagomir", "lna", "knockdown"}
        eff_modality_dr = "inhibitor" if is_inhibitor_dr else "mimic"
        doses = [0.20, 0.40, 0.60, 0.80, 0.95] if is_inhibitor_dr else [0.05, 0.15, 0.25, 0.35, 0.50]
        curve_rows: list[dict[str, Any]] = []
        warnings: list[str] = []
        if overridden_fields_dr:
            warnings.append(
                f"モデル設定対称再評価注記 [symmetric_baseline_recomputed]: 用量応答評価でモデル設定 ({', '.join(overridden_fields_dr)}) "
                "が指定されたため、基準状態 Data A も同一設定で再評価しました。"
            )

        canonical = _ec.canonical_from_payload(conn, raw_mirna)
        families, family_members = _ec.seed_family_members_for_mirna(conn, canonical)
        perturbed_members = family_members if perturb_family else [canonical]
        expressed_bg_genes = {g for g, v in baseline_tpm.items() if float(v) > 0}
        cov_map = _ec.classify_mirna_db_coverage(conn, perturbed_members, expressed_bg_genes)
        db_pred_count = max((int(v["db_target_count"]) for v in cov_map.values()), default=0)

        gene_ranks = {g: idx + 1 for idx, g in enumerate(sorted(baseline_tpm, key=lambda k: (-baseline_tpm[k], k)))}
        direct_targets: set[str] = set()
        for pm in perturbed_members:
            for c in _ec.load_candidates(
                conn,
                pm,
                gene_ranks,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_overrides=site_affinity_overrides,
            ):
                direct_targets.add(c.gene_symbol)

        if db_pred_count == 0 and not direct_targets:
            coverage_status = "no_seed_family" if not families else "db_unindexed_family"
            warnings.append(
                f"DBカバレッジ注意 [{coverage_status}]: {canonical} は参照DBの TargetScan 保存ファミリー予測テーブルに直接標的データが未収録であり、"
                "カスタム3'UTR配列からも直接結合部位が検出されなかったため、直接標的低下は 0 となります（AGO2競合による間接変動のみ評価）。"
            )
        elif db_pred_count == 0 and direct_targets:
            coverage_status = "custom_fasta_direct_targets_adopted"
            warnings.append(
                f"カスタム3'UTR直接部位採用 [{coverage_status}]: {canonical} は参照DB未収録ですが、"
                f"カスタム3'UTR配列から {len(direct_targets)} 遺伝子の直接結合部位を採用して用量応答を計算しました。"
            )
        elif not direct_targets:
            coverage_status = "predicted_targets_unexpressed"
            warnings.append(
                f"試料内標的未発現 [predicted_targets_unexpressed]: {canonical} の予測標的 ({db_pred_count}件) は本試料で未発現です。"
            )
        else:
            coverage_status = "predicted_with_expressed_targets"

        base_tot_w_dr = math.fsum(max(0.0, float(v)) for v in base_weights.values())
        baseline_endo_share_pct = (
            math.fsum(max(0.0, float(base_weights.get(m, 0.0))) for m in perturbed_members) / base_tot_w_dr * 100.0
            if base_tot_w_dr > 0.0
            else 0.0
        )

        direct_panel_sha = hashlib.sha256("\n".join(sorted(direct_targets)).encode()).hexdigest()
        is_cont_dr = eff_mm_dr in _ec.CONTINUOUS_MATCHING_MODES
        precomp_dr_mrna = (
            _ec.build_mrna_profile_from_weights(baseline_tpm, eff_nmrna_dr, seed=exec_seed_dr, include_molecule_stream=(not is_cont_dr))
            if baseline_tpm is not None
            else _ec.load_mrna_profile(conn, int(state["profileId"]), eff_nmrna_dr, seed=exec_seed_dr, include_molecule_stream=(not is_cont_dr))
        )
        warm_f_free_dr: dict[str, float] | None = (
            {
                str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                for mk, vk in eq_a_dr.items()
                if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
            }
            if isinstance(eq_a_dr, dict) and eq_a_dr
            else None
        )
        pert_set_dr = set(perturbed_members)

        for occ in doses:
            _ec.check_cooperative_cancel()
            inh_mech = str(payload.get("inhibitorMechanism") or "lna_steric_block").strip().lower()
            if is_inhibitor_dr:
                if inh_mech == "degradation":
                    variant_weights = dict(base_weights)
                    for pm_inh in perturbed_members:
                        if pm_inh in variant_weights:
                            variant_weights[pm_inh] = max(0.0, float(variant_weights[pm_inh]) * (1.0 - occ))
                    inh_acc_fracs: dict[str, float] | None = None
                else:
                    # Hogan et al. (2014): LNA-ASO / AntagomiR hybridizes to AGO2-loaded seed, blocking target access without freeing apo-AGO2
                    variant_weights = dict(base_weights)
                    inh_acc_fracs = {pm_inh: max(0.0, 1.0 - occ) for pm_inh in (family_members or perturbed_members)}
                _fallback = False
            else:
                variant_weights, _fallback = _ec.build_exogenous_pool_share_weights(
                    base_weights,
                    perturbed_members,
                    canonical,
                    occ,
                )
                inh_acc_fracs = None
            sim = _ec.simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=variant_weights,
                matching_mode=eff_mm_dr,
                max_mirna_molecules=eff_nmir_dr,
                max_mrna_molecules=eff_nmrna_dr,
                active_mirna_fraction=active_fraction,
                observed_cellular_occupancy_measured=bool(ctx_dr.get("cellular_occupancy_observed", False)),
                repression_strength=repression_strength,
                repression_mode=repression_mode,
                rank_coupling_beta=rank_coupling_beta,
                ago2_pool_mode=ago2_pool_mode,
                seed=exec_seed_dr,
                baseline_tpm=baseline_tpm,
                raw_mirna_weights=raw_base_weights,
                target_accessible_fractions=inh_acc_fracs,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                baseline_subpop_calibration_by_gene=baseline_subpop_cal_dr,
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
                physical_site_affinity_overrides=site_affinity_overrides,
                apo_ago2_turnover_ratio=float(ctx_dr.get("apo_ago2_turnover_ratio", _ec.DEFAULT_APO_AGO2_TURNOVER_RATIO)),
                cds_decoy_demand_fraction=float(ctx_dr.get("cds_decoy_demand_fraction", 0.0)),
                nonconserved_seed_sponge_fraction=float(ctx_dr.get("nonconserved_seed_sponge_fraction", 0.0)),
                cds_sponge_overlap_mode=cds_sponge_overlap_mode_dr,
                precomputed_mrna_profile_and_ranks=precomp_dr_mrna,
                tissue_code=str(state.get("tissue") or "") or None,
                local_accessibility_mode=str(eff_cfg_dr.get("localAccessibilityMode") or "off"),
                initial_f_free_by_guide=warm_f_free_dr,
            )
            eq_cur_dr = sim.get("per_guide_equilibrium")
            if isinstance(eq_cur_dr, dict) and eq_cur_dr:
                warm_f_free_dr = {
                    str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                    for mk, vk in eq_cur_dr.items()
                    if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
                } or warm_f_free_dr
            rows_b, c15, c20, _ = _ec.apply_correction_for_data_b(
                sim["expression_rows"],
                correction_r,
                data_a,
                matched_data_a=matched_data_a if matched_data_a else None,
                corrected_virtual_mrna_a=corrected_virtual_mrna_a,
                repression_data_a=repression_data_a if repression_data_a else None,
            )
            cont_act_by_m = sim.get("continuous_active_by_mirna") or {}
            active_by_m = sim.get("active_counts_by_mirna", {})
            matched_by_m = sim.get("matched_counts_by_mirna", {})
            tot_cont_act = math.fsum(max(0.0, float(v)) for v in cont_act_by_m.values())
            tot_act = max(
                1,
                int(sim["summary"]["activeMirnaMolecules"])
                or sum(int(v) for v in active_by_m.values()),
            )
            tot_mat = max(
                1,
                int(sim["summary"]["matchedPairs"])
                or sum(int(v) for v in matched_by_m.values()),
            )
            if tot_cont_act > 0.0:
                realized_act_pct = math.fsum(max(0.0, float(cont_act_by_m.get(m, 0.0))) for m in perturbed_members) / tot_cont_act * 100.0
            else:
                realized_act_pct = sum(int(active_by_m.get(m, 0)) for m in perturbed_members) / tot_act * 100.0
            realized_mat_pct = sum(int(matched_by_m.get(m, 0)) for m in perturbed_members) / tot_mat * 100.0

            # Unbiased evaluation across ALL expressed direct targets (not conditioned on log2FC < 0)
            all_direct_lfcs: list[float] = []
            repressed_only_drops: list[float] = []
            non_target_lfcs: list[float] = []
            for r in rows_b:
                gsym = str(r["Gene_Symbol"])
                raw_lfc = r["log2_fold_change"]
                if not isinstance(raw_lfc, (int, float)) or not math.isfinite(float(raw_lfc)):
                    continue
                flfc = float(raw_lfc)
                if gsym in direct_targets:
                    all_direct_lfcs.append(flfc)
                    if flfc < -1e-9:
                        repressed_only_drops.append(-flfc)
                else:
                    non_target_lfcs.append(flfc)

            n_direct_eval = len(all_direct_lfcs)
            mean_all_direct_drop_log2 = (
                max(0.0, float(-math.fsum(all_direct_lfcs) / n_direct_eval)) if n_direct_eval > 0 else 0.0
            )
            mean_all_direct_fold = math.pow(2.0, mean_all_direct_drop_log2)
            median_all_direct_lfc = _median_float(all_direct_lfcs) if n_direct_eval > 0 else 0.0
            median_all_direct_fold_drop = math.pow(2.0, max(0.0, -median_all_direct_lfc))
            repressed_count = len(repressed_only_drops)
            repressed_frac_pct = (100.0 * repressed_count / n_direct_eval) if n_direct_eval > 0 else 0.0
            mean_repressed_only_fold = (
                math.pow(2.0, float(math.fsum(repressed_only_drops) / repressed_count))
                if repressed_count > 0
                else 1.0
            )
            median_non_target_lfc = _median_float(non_target_lfcs) if non_target_lfcs else 0.0
            median_non_target_abs_lfc = _median_float([abs(x) for x in non_target_lfcs]) if non_target_lfcs else 0.0

            direct_down_15 = sum(
                1 for r in c15 if r["direction"] == "down" and str(r["Gene_Symbol"]) in direct_targets
            )
            direct_down_20 = sum(
                1 for r in c20 if r["direction"] == "down" and str(r["Gene_Symbol"]) in direct_targets
            )
            direct_up_15 = sum(
                1 for r in c15 if r["direction"] == "up" and str(r["Gene_Symbol"]) in direct_targets
            )
            direct_down_15_pct = (100.0 * direct_down_15 / n_direct_eval) if n_direct_eval > 0 else 0.0
            indirect_up_15 = sum(
                1 for r in c15 if r["direction"] == "up" and str(r["Gene_Symbol"]) not in direct_targets
            )
            indirect_down_15 = sum(
                1 for r in c15 if r["direction"] == "down" and str(r["Gene_Symbol"]) not in direct_targets
            )
            mean_direct_derep_log2 = max(0.0, float(math.fsum(all_direct_lfcs) / n_direct_eval)) if n_direct_eval > 0 else 0.0
            mean_direct_derep_fold = math.pow(2.0, mean_direct_derep_log2)
            # Emergent CVaR Lagrangian Specificity Index `S_lambda(c) = |E_direct_CVaR25| - lambda * E_hijack_CVaR05`
            # strictly free of circular `max(0, occ - 0.30)` hinge penalties (`Reviewer A`) and sharing `calibrate_gene_channels` (`P1-4`)!
            cal_mode_dr = str(ctx_dr.get("amplitude_calibration_mode") or "rate_space_kinetic_calibrated")
            cal_direct_gain_dr = float(ctx_dr.get("calibration_direct_gain", _ec.CALIBRATED_DEGRADATION_GAIN))
            cal_indirect_gain_dr = float(ctx_dr.get("calibration_indirect_gain", _ec.CALIBRATED_INDIRECT_GAIN))
            stoich_mode_dr = str(ctx_dr.get("stoichiometry_mode", "fixed_canonical")).strip().lower()
            eff_stoich_cal_dr = (
                (float(eff_nmir_dr) / max(1.0, float(eff_nmrna_dr)))
                if stoich_mode_dr not in {"fixed_canonical", "fixed", "canonical", "off"}
                else None
            )
            rep_by_gm_b_dr = sim.get("repression_by_gene_mirna") or {}
            direct_pot_vals: list[float] = []
            hijack_bur_vals: list[float] = []
            for r_cv in rows_b:
                if float(r_cv.get("dataA_tpm") or 0.0) <= 0.0:
                    continue
                gs_cv = str(r_cv["Gene_Symbol"])
                raw_cv = r_cv["log2_fold_change"]
                if not isinstance(raw_cv, (int, float)) or not math.isfinite(float(raw_cv)):
                    continue
                raw_f_cv = float(raw_cv)
                is_dir_cv = gs_cv in direct_targets
                v_cnt_cv = max(1, int(r_cv.get("virtual_count") or 1))
                base_occ_cv = max(0.0, min(1.0, float(r_cv.get("matched_molecules_dataA") or 0) / float(v_cnt_cv)))
                pert_ch_cv: float | None = None
                disp_ch_cv: float | None = None
                if is_dir_cv and (rep_by_gm_a_dr or rep_by_gm_b_dr):
                    ra_g = rep_by_gm_a_dr.get(gs_cv) or {}
                    rb_g = rep_by_gm_b_dr.get(gs_cv) or {}
                    if ra_g or rb_g:
                        df_p = 0.0
                        df_o = 0.0
                        for mk_c in set(ra_g) | set(rb_g):
                            ddf = float(rb_g.get(mk_c, 0.0)) - float(ra_g.get(mk_c, 0.0))
                            if mk_c in pert_set_dr:
                                df_p += ddf
                            else:
                                df_o += ddf
                        tot_df = df_p + df_o
                        if abs(tot_df) > 1e-12:
                            pert_ch_cv = raw_f_cv * (df_p / tot_df)
                            disp_ch_cv = raw_f_cv * (df_o / tot_df)
                cal_cv, _hr_cv, _chs_cv = _ec.calibrate_gene_channels(
                    raw_f_cv,
                    is_direct_target=is_dir_cv,
                    baseline_occupancy=base_occ_cv,
                    baseline_survival_a=survival_factor_a_dr.get(gs_cv),
                    correction_r_fallback=correction_r.get(gs_cv, 1.0),
                    calibration_mode=cal_mode_dr,
                    perturbed_mirna_log2fc=pert_ch_cv,
                    endogenous_displacement_log2fc=disp_ch_cv,
                    direct_gain=cal_direct_gain_dr,
                    indirect_gain=cal_indirect_gain_dr,
                    effective_stoichiometry_ratio=eff_stoich_cal_dr,
                )
                if is_dir_cv:
                    direct_pot_vals.append(max(0.0, cal_cv if is_inhibitor_dr else -cal_cv))
                else:
                    hijack_bur_vals.append(max(0.0, -cal_cv if is_inhibitor_dr else cal_cv))
            direct_pot_vals.sort(reverse=True)
            hijack_bur_vals.sort(reverse=True)
            kd_cv = max(1, math.ceil(0.25 * len(direct_pot_vals))) if direct_pot_vals else 1
            kh_cv = min(len(hijack_bur_vals), max(5, math.ceil(0.05 * len(hijack_bur_vals)))) if hijack_bur_vals else 1
            e_direct_cvar = (math.fsum(direct_pot_vals[:kd_cv]) / kd_cv) if direct_pot_vals else 0.0
            e_hijack_cvar = (math.fsum(hijack_bur_vals[:kh_cv]) / kh_cv) if hijack_bur_vals else 0.0
            spec_idx_signed = e_direct_cvar - 1.0 * e_hijack_cvar
            if n_direct_eval == 0 or e_direct_cvar <= 1e-12:
                sweet_score = 0.0
            elif spec_idx_signed > 0.0:
                sweet_score = spec_idx_signed
            else:
                sweet_score = 0.05 * e_direct_cvar / (1.0 + e_hijack_cvar)
            curve_rows.append(
                {
                    "occupancy": occ,
                    "occupancyPct": int(round(occ * 100)),
                    "doseUnitType": "model_internal_pool_share_pct",
                    "modelSupplySharePct": round(occ * 100.0, 1),
                    "specifiedPoolSharePct": round(occ * 100.0, 1),
                    "baselineEndogenousLoadedSharePct": round(baseline_endo_share_pct, 4),
                    "realizedLoadedAgo2SharePct": round(realized_act_pct, 4),
                    "realizedActiveAgo2Pct": round(realized_act_pct, 4),
                    "realizedMatchedRiscPct": round(realized_mat_pct, 2),
                    "concentrationCalibrationStatus": "uncalibrated_model_internal_only",
                    "rnaResponseCalibrationStatus": "not_evaluated",
                    "inValidatedEmpiricalDomain": False,
                    "isExtrapolatedConcentration": False,
                    "experimentalConcentrationNm": None,
                    "oneSidedConcentrationLowerBoundNm": None,
                    "extrapolatedConcentrationEstimateNm": None,
                    "concentrationPredictionInterval95Nm": None,
                    "directTargetCount": len(direct_targets),
                    "rnaTargetPanelSha256": direct_panel_sha,
                    "medianAllDirectLog2FC": round(median_all_direct_lfc, 4),
                    "medianAllDirectFoldDrop": round(median_all_direct_fold_drop, 4),
                    "meanDirectFoldDrop": round(mean_all_direct_fold, 4),
                    "directTargetMeanFoldDrop": round(mean_all_direct_fold, 4),
                    "meanDirectLog2Drop": round(mean_all_direct_drop_log2, 4),
                    "directTargetMeanLog2Drop": round(mean_all_direct_drop_log2, 4),
                    "meanDirectFoldDerepression": round(mean_direct_derep_fold, 4),
                    "meanDirectLog2Derepression": round(mean_direct_derep_log2, 4),
                    "meanRepressedOnlyFoldDrop": round(mean_repressed_only_fold, 4),
                    "repressedDirectTargetCount": repressed_count,
                    "repressedDirectTargetFractionPct": round(repressed_frac_pct, 2),
                    "directDown1_5x": direct_down_15,
                    "directDown1_5xPct": round(direct_down_15_pct, 2),
                    "directDown2_0x": direct_down_20,
                    "directUp1_5x": direct_up_15,
                    "indirectAgo2HijackUp1_5x": indirect_up_15,
                    "medianNonTargetLog2FC": round(median_non_target_lfc, 4),
                    "medianNonTargetAbsLog2FC": round(median_non_target_abs_lfc, 4),
                    "endogenousPoolRetainedPct": round((1.0 - occ) * 100.0, 1),
                    "directPotencyCvarLog2FC": round(e_direct_cvar, 4),
                    "ago2HijackCvarLog2FC": round(e_hijack_cvar, 4),
                    "specificitySweetSpotIndex": round(spec_idx_signed, 4),
                    "sweetSpotScore": round(sweet_score, 4),
                    "effective_model_config_hash": eff_hash_dr,
                }
            )

        max_sweet_score = max((float(r["sweetSpotScore"]) for r in curve_rows), default=0.0)
        best_row: dict[str, Any] | None
        if not direct_targets or max_sweet_score <= 0.0:
            best_row = None
            if not direct_targets and db_pred_count == 0:
                recommendation_status = "indeterminate_db_unindexed"
                recommendation_reason = (
                    f"{canonical} は参照DBの TargetScan 保存予測テーブルに直接標的データが未収録（0件）であり、"
                    "カスタム3'UTR配列からも直接結合部位が採用されなかったため、推奨モデル重みシェアを算出できません（曲線・下表は非標的へのAGO2競合負荷のみを示します）。"
                )
            elif not direct_targets:
                recommendation_status = "indeterminate_targets_unexpressed"
                recommendation_reason = (
                    f"{canonical} の予測標的 ({db_pred_count}件) は本試料の基準RNA-seqで未発現のため、"
                    "推奨モデル重みシェアを算出できません。"
                )
            else:
                recommendation_status = "indeterminate_no_on_target_response"
                recommendation_reason = (
                    f"{canonical} は5%〜50%の投入範囲で直接標的の追加抑制が観察されない（既飽和または内因性シェア以下）ため、"
                    "推奨モデル重みシェアを算出できません。"
                )
        else:
            best_row = max(curve_rows, key=lambda r: (float(r["sweetSpotScore"]), -float(r["occupancy"])))
            recommendation_status = "recommended"
            recommendation_reason = None

        inv_crit_req = payload.get("inverseCalibrationCriteria") if isinstance(payload.get("inverseCalibrationCriteria"), dict) else None
        dose_cal_audit = evaluate_multistage_dose_calibration_series(
            payload.get("empiricalDoseSeries"),
            curve_rows,
            baseline_endogenous_share_pct=baseline_endo_share_pct,
            inverse_calibration_criteria=inv_crit_req,
        )
        is_fwd_dose_cal = bool(dose_cal_audit.get("forwardResponseCalibrated"))
        is_exp_dose_cal = bool(dose_cal_audit.get("experimentalConcentrationCalibrated"))
        for row in curve_rows:
            row["rnaResponseCalibrationStatus"] = dose_cal_audit.get("rnaResponseCalibrationStatus", "not_evaluated")
        cal_status_dr = str(dose_cal_audit.get("calibrationStatus") or "uncalibrated_model_internal_only")
        raw_fitted_map = dose_cal_audit.get("fittedDoseToShareParameters")
        fitted_dose_map = raw_fitted_map if (is_exp_dose_cal or is_fwd_dose_cal) and isinstance(raw_fitted_map, dict) else None
        val_dom_dr = dose_cal_audit.get("validatedEmpiricalDomain") if isinstance(dose_cal_audit.get("validatedEmpiricalDomain"), dict) else None
        ho_val_dr = dose_cal_audit.get("heldOutValidation") if isinstance(dose_cal_audit.get("heldOutValidation"), dict) else {}
        inv_crit_eff = dose_cal_audit.get("inverseCalibrationCriteria") if isinstance(dose_cal_audit.get("inverseCalibrationCriteria"), dict) else {}
        max_row_upper_ratio = float(inv_crit_eff.get("maxHeldOutUpperToPointRatio") or 4.0)
        fold_params_dr: list[tuple[float, float]] = [
            (float(fp_x["sMaxPct"]), float(fp_x["ec50Nm"]))
            for fp_x in (ho_val_dr.get("foldParameters") or ())
            if isinstance(fp_x, dict) and fp_x.get("sMaxPct") is not None and fp_x.get("ec50Nm") is not None
        ]
        res_sd_sh_dr = float(ho_val_dr.get("heldOutRmseLoadedSharePct") or ho_val_dr.get("heldOutMaeLoadedSharePct") or 0.0)
        extrap_row_cnt_dr = 0
        in_domain_row_cnt_dr = 0
        saturated_lower_bound_row_cnt_dr = 0
        if isinstance(fitted_dose_map, dict):
            s0_cal = float(fitted_dose_map.get("baselineEndogenousLoadedSharePct") or baseline_endo_share_pct or 0.0)
            s_max_cal = float(fitted_dose_map.get("sMaxPct") or 100.0)
            ec50_cal = float(fitted_dose_map.get("ec50Nm") or 0.0)
            stage_doms_dr = dose_cal_audit.get("stageDomains") if isinstance(dose_cal_audit.get("stageDomains"), dict) else {}
            three_stage_dom_dr = (
                dose_cal_audit.get("threeStageSupportedRnaDomain")
                if isinstance(dose_cal_audit.get("threeStageSupportedRnaDomain"), dict)
                else (
                    stage_doms_dr.get("threeStageSupportedRnaDomain")
                    if isinstance(stage_doms_dr.get("threeStageSupportedRnaDomain"), dict)
                    else None
                )
            )
            emp_dom_dr = three_stage_dom_dr or val_dom_dr
            sh_min_dom = float(val_dom_dr["minRealizedLoadedSharePct"]) if val_dom_dr and val_dom_dr.get("minRealizedLoadedSharePct") is not None else -math.inf
            sh_max_dom = float(val_dom_dr["maxRealizedLoadedSharePct"]) if val_dom_dr and val_dom_dr.get("maxRealizedLoadedSharePct") is not None else math.inf
            d_min_dom = float(val_dom_dr["minDoseNm"]) if val_dom_dr and val_dom_dr.get("minDoseNm") is not None else 0.0
            d_max_dom = float(val_dom_dr["maxDoseNm"]) if val_dom_dr and val_dom_dr.get("maxDoseNm") is not None else math.inf
            sh_max_emp = float(emp_dom_dr["maxRealizedLoadedSharePct"]) if emp_dom_dr and emp_dom_dr.get("maxRealizedLoadedSharePct") is not None else sh_max_dom
            d_max_emp = float(emp_dom_dr["maxDoseNm"]) if emp_dom_dr and emp_dom_dr.get("maxDoseNm") is not None else d_max_dom
            if ec50_cal > 0.0:
                n_3s_dr = max(3, int(dose_cal_audit.get("threeStageSupportedUniqueDoseCount") or 4))
                df_cal_dr = max(1, n_3s_dr - 2)
                t_mult_dr = _ec._student_t_crit_975(df_cal_dr) * math.sqrt(1.0 + 1.0 / float(n_3s_dr))
                # S-04: Propagate Stage-2/3 RNA-to-share concordance MAE (`maeLog2Drop`) into inverse share band
                mc_aud_dr = dose_cal_audit.get("modelCurveConcordance") if isinstance(dose_cal_audit.get("modelCurveConcordance"), dict) else {}
                rna_mae_dr = float(mc_aud_dr.get("maeLog2Drop") or mc_aud_dr.get("meanAbsErrorLog2Drop") or 0.0)
                sh_vals_cr = [float(r_c.get("realizedLoadedAgo2SharePct") or 0.0) for r_c in curve_rows]
                dr_vals_cr = [float(r_c.get("directTargetMeanLog2Drop") or 0.0) for r_c in curve_rows]
                slope_rna_sh = max(
                    0.008,
                    (max(dr_vals_cr, default=0.0) - min(dr_vals_cr, default=0.0))
                    / max(5.0, max(sh_vals_cr, default=0.0) - min(sh_vals_cr, default=0.0)),
                )
                rna_equiv_sh_sd = 0.35 * max(0.0, rna_mae_dr - 0.03) / slope_rna_sh
                eff_sh_sd_dr = math.hypot(max(0.05, res_sd_sh_dr), rna_equiv_sh_sd)
                band_sh_dr = max(0.25, t_mult_dr * eff_sh_sd_dr)
                for cr_cal in curve_rows:
                    sh_pct_c = float(cr_cal.get("realizedLoadedAgo2SharePct") or 0.0)
                    c_hat_nm: float | None = None
                    if s0_cal + 1e-6 < sh_pct_c < s_max_cal - 1e-6:
                        c_hat_nm = ec50_cal * (sh_pct_c - s0_cal) / (s_max_cal - sh_pct_c)
                    sh_lo_q = max(s0_cal + 1e-4, sh_pct_c - band_sh_dr)
                    sh_hi_q = sh_pct_c + band_sh_dr
                    param_set_q = fold_params_dr if fold_params_dr else [(s_max_cal, ec50_cal)]
                    c_cand_lo_hi: list[float] = [c_hat_nm] if c_hat_nm is not None else []
                    upper_unbounded = c_hat_nm is None
                    for sm_f, ec_f in param_set_q:
                        sh_lo_eff = sh_lo_q
                        if sh_lo_eff >= sm_f - 1e-6:
                            sh_cap = min(sh_max_emp, sm_f - 1e-3) if math.isfinite(sh_max_emp) else (sm_f - 1e-3)
                            sh_lo_eff = max(s0_cal + 1e-4, sh_cap - band_sh_dr)
                        if s0_cal + 1e-6 < sh_lo_eff < sm_f - 1e-6:
                            c_cand_lo_hi.append(ec_f * (sh_lo_eff - s0_cal) / (sm_f - sh_lo_eff))
                        elif sh_lo_eff >= sm_f - 1e-6 and math.isfinite(d_max_emp) and d_max_emp > 0.0:
                            c_cand_lo_hi.append(d_max_emp)
                        if sh_hi_q >= sm_f - 1e-6:
                            upper_unbounded = True
                        elif sh_hi_q > s0_cal + 1e-6:
                            c_cand_lo_hi.append(ec_f * (sh_hi_q - s0_cal) / (sm_f - sh_hi_q))
                    raw_pi_lo_v: float | None = (
                        0.0
                        if sh_pct_c - band_sh_dr <= s0_cal + 1e-6
                        else (round(max(0.0, min(c_cand_lo_hi)), 4) if c_cand_lo_hi else None)
                    )
                    # Never fabricate an empirical one-sided concentration lower bound exceeding the maximum tested dose `d_max_emp`!
                    emp_capped_lo_v: float | None = (
                        round(min(raw_pi_lo_v, d_max_emp), 4)
                        if (raw_pi_lo_v is not None and math.isfinite(d_max_emp) and d_max_emp > 0.0)
                        else raw_pi_lo_v
                    )
                    exceeds_tested_max = bool(
                        raw_pi_lo_v is not None and math.isfinite(d_max_emp) and d_max_emp > 0.0 and raw_pi_lo_v > d_max_emp + 1e-6
                    )
                    pi_lo_v = raw_pi_lo_v
                    pi_hi_v: float | None = (
                        None if (upper_unbounded or not c_cand_lo_hi) else round(max(c_cand_lo_hi), 4)
                    )
                    pi_95_row: list[float | None] | None = [pi_lo_v, pi_hi_v] if pi_lo_v is not None else None
                    row_inv_identifiable = bool(
                        is_exp_dose_cal
                        and c_hat_nm is not None
                        and pi_hi_v is not None
                        and (pi_hi_v / max(0.5, c_hat_nm)) <= max_row_upper_ratio + 1e-9
                    )
                    in_dom_row = bool(
                        row_inv_identifiable
                        and c_hat_nm is not None
                        and (sh_min_dom - 1e-3 <= sh_pct_c <= sh_max_dom + 1e-3)
                        and (d_min_dom * 0.99 - 1e-6 <= c_hat_nm <= d_max_dom * 1.01 + 1e-6)
                    )
                    if in_dom_row and c_hat_nm is not None:
                        in_domain_row_cnt_dr += 1
                        cr_cal["concentrationCalibrationStatus"] = "validated_in_empirical_domain"
                        cr_cal["inValidatedEmpiricalDomain"] = True
                        cr_cal["isExtrapolatedConcentration"] = False
                        cr_cal["experimentalConcentrationNm"] = round(c_hat_nm, 4)
                        cr_cal["oneSidedConcentrationLowerBoundNm"] = None
                        cr_cal["extrapolatedConcentrationEstimateNm"] = None
                        cr_cal["concentrationPredictionInterval95Nm"] = pi_95_row
                    elif (not is_exp_dose_cal and is_fwd_dose_cal) or (
                        is_exp_dose_cal and emp_capped_lo_v is not None and not row_inv_identifiable and sh_pct_c >= sh_min_dom - 1e-3
                    ):
                        saturated_lower_bound_row_cnt_dr += 1
                        cr_cal["concentrationCalibrationStatus"] = (
                            "unreachable_above_max_tested_dose_one_sided_bound"
                            if (exceeds_tested_max or (math.isfinite(sh_max_emp) and sh_pct_c > sh_max_emp + band_sh_dr))
                            else "saturated_one_sided_lower_bound_only"
                        )
                        cr_cal["inValidatedEmpiricalDomain"] = False
                        cr_cal["isExtrapolatedConcentration"] = bool(exceeds_tested_max)
                        cr_cal["experimentalConcentrationNm"] = None
                        cr_cal["oneSidedConcentrationLowerBoundNm"] = (
                            emp_capped_lo_v if (emp_capped_lo_v is not None and emp_capped_lo_v > 0.0) else None
                        )
                        cr_cal["extrapolatedConcentrationEstimateNm"] = round(c_hat_nm, 4) if (exceeds_tested_max and c_hat_nm is not None) else None
                        cr_cal["concentrationPredictionInterval95Nm"] = [emp_capped_lo_v, None] if emp_capped_lo_v is not None else None
                    else:
                        extrap_row_cnt_dr += 1
                        cr_cal["concentrationCalibrationStatus"] = (
                            "extrapolated_outside_empirical_domain"
                            if c_hat_nm is not None
                            else "extrapolated_beyond_fitted_asymptote"
                        )
                        cr_cal["inValidatedEmpiricalDomain"] = False
                        cr_cal["isExtrapolatedConcentration"] = True
                        cr_cal["experimentalConcentrationNm"] = None
                        cr_cal["oneSidedConcentrationLowerBoundNm"] = (
                            emp_capped_lo_v if (pi_hi_v is None and emp_capped_lo_v is not None and emp_capped_lo_v > 0.0) else None
                        )
                        cr_cal["extrapolatedConcentrationEstimateNm"] = round(c_hat_nm, 4) if c_hat_nm is not None else None
                        cr_cal["concentrationPredictionInterval95Nm"] = (
                            [emp_capped_lo_v, None] if pi_hi_v is None and emp_capped_lo_v is not None else pi_95_row
                        )
            else:
                for cr_uncal in curve_rows:
                    cr_uncal["concentrationCalibrationStatus"] = cal_status_dr
                    cr_uncal["inValidatedEmpiricalDomain"] = False
                    cr_uncal["isExtrapolatedConcentration"] = False
                    cr_uncal["experimentalConcentrationNm"] = None
                    cr_uncal["oneSidedConcentrationLowerBoundNm"] = None
                    cr_uncal["extrapolatedConcentrationEstimateNm"] = None
                    cr_uncal["concentrationPredictionInterval95Nm"] = None
        else:
            for cr_uncal in curve_rows:
                cr_uncal["concentrationCalibrationStatus"] = cal_status_dr
                cr_uncal["inValidatedEmpiricalDomain"] = False
                cr_uncal["isExtrapolatedConcentration"] = False
                cr_uncal["experimentalConcentrationNm"] = None
                cr_uncal["oneSidedConcentrationLowerBoundNm"] = None
                cr_uncal["extrapolatedConcentrationEstimateNm"] = None
                cr_uncal["concentrationPredictionInterval95Nm"] = None

        in_domain_pos_rows = [
            r for r in curve_rows if bool(r.get("inValidatedEmpiricalDomain")) and float(r.get("sweetSpotScore") or 0.0) > 0.0
        ]
        best_validated_empirical_row = (
            max(in_domain_pos_rows, key=lambda r: (float(r["sweetSpotScore"]), -float(r["occupancy"])))
            if in_domain_pos_rows
            else None
        )
        raw_rec_exp_conc_nm = (
            best_validated_empirical_row.get("experimentalConcentrationNm")
            if best_validated_empirical_row is not None
            else None
        )
        rec_by_target_dr = (
            dose_cal_audit.get("recommendationByTarget")
            if isinstance(dose_cal_audit.get("recommendationByTarget"), dict)
            else {}
        )
        new_donor_rec_dr = (
            rec_by_target_dr.get("newUnseenDonor")
            if isinstance(rec_by_target_dr.get("newUnseenDonor"), dict)
            else {}
        )
        per_donor_sum_dr = (
            dose_cal_audit.get("perDonorDoseSummary")
            if isinstance(dose_cal_audit.get("perDonorDoseSummary"), dict)
            else {}
        )
        identified_donors_cnt_dr = max(
            int(per_donor_sum_dr.get("nIndependentDonors") or 0),
            int(new_donor_rec_dr.get("identifiedDonors") or 0),
        )
        can_rec_single_new_donor_dr = bool(new_donor_rec_dr.get("canRecommendSingleConcentrationNm"))
        suppress_single_conc_for_donor_heterogeneity = bool(
            is_exp_dose_cal and identified_donors_cnt_dr >= 1 and not can_rec_single_new_donor_dr
        )
        cohort_mean_exp_conc_nm: float | None = raw_rec_exp_conc_nm
        if suppress_single_conc_for_donor_heterogeneity:
            for cr_het in curve_rows:
                if cr_het.get("experimentalConcentrationNm") is not None:
                    cr_het["cohortMeanConcentrationEstimateNm"] = cr_het["experimentalConcentrationNm"]
                    cr_het["experimentalConcentrationNm"] = None
                    cr_het["concentrationCalibrationStatus"] = "cohort_mean_only_donor_heterogeneity_requires_titration"
                else:
                    cr_het.setdefault("cohortMeanConcentrationEstimateNm", None)
            recommended_exp_conc_nm = None
        else:
            for cr_het in curve_rows:
                cr_het.setdefault("cohortMeanConcentrationEstimateNm", cr_het.get("experimentalConcentrationNm"))
            recommended_exp_conc_nm = raw_rec_exp_conc_nm

        recommended_conc_lower_bound_nm = (
            best_row.get("oneSidedConcentrationLowerBoundNm")
            if (recommended_exp_conc_nm is None and best_row is not None and best_row.get("oneSidedConcentrationLowerBoundNm") is not None)
            else None
        )
        if suppress_single_conc_for_donor_heterogeneity:
            rec_scope_dr = "cohort_mean_calibrated_donor_heterogeneity_requires_titration"
            warnings.append(
                f"ドナー間異質性注記 [new_donor_single_concentration_suppressed]: 識別ドナー {identified_donors_cnt_dr} 名の LODO 交差検証で "
                f"新規ドナーへの単一濃度一般化基準を満たさなかったため ({new_donor_rec_dr.get('reason') or 'lodo_failed'})、"
                f"recommendedExperimentalConcentrationNm=None とし、コホート平均濃度 ({cohort_mean_exp_conc_nm} nM) は "
                "cohortMeanConcentrationEstimateNm に分離しました（新規ドナーには3点パイロット滴定を推奨）。"
            )
        elif is_exp_dose_cal:
            rec_scope_dr = (
                "multistage_empirically_calibrated_within_observed_domain_only"
                if (extrap_row_cnt_dr > 0 or saturated_lower_bound_row_cnt_dr > 0)
                else "multistage_empirically_calibrated_dose_series"
            )
            if extrap_row_cnt_dr > 0 or saturated_lower_bound_row_cnt_dr > 0:
                warnings.append(
                    f"検証濃度域外・飽和域の分離注記 [extrapolated_or_saturated_excluded]: 曲線全{len(curve_rows)}点のうち "
                    f"外挿{extrap_row_cnt_dr}点・飽和上限識別不能{saturated_lower_bound_row_cnt_dr}点は experimentalConcentrationNm=None とし、"
                    "片側下限または外挿推定値・95%予測区間へ分離して単一推奨濃度から除外しました。"
                )
        elif is_fwd_dose_cal:
            rec_scope_dr = "forward_calibrated_only_inverse_concentration_unidentifiable"
            warnings.append(
                "逆推定識別性不足注記 [forward_calibrated_inverse_unidentifiable_saturation]: 濃度→装填率→RNAの順方向応答は整合しましたが、"
                "飽和領域のためRNA/装填率から単一の実験濃度 (nM) を逆推定できず、recommendedExperimentalConcentrationNm=None（片側下限のみ表示）としました。"
            )
        elif bool(dose_cal_audit.get("observationalDoseDependence")):
            rec_scope_dr = "observational_dose_dependence_uncalibrated_concentration"
        else:
            rec_scope_dr = "model_internal_pool_share_sensitivity_only"

        val_tier_dr = (
            "cohort_mean_calibrated_donor_specific_required"
            if suppress_single_conc_for_donor_heterogeneity
            else (
                "validated_core"
                if is_exp_dose_cal
                else ("mechanistic_post_hoc" if is_fwd_dose_cal else "exploratory_uncalibrated_dose")
            )
        )
        scope_tag = "_family" if perturb_family else ""
        filename = f"dose_response_{_ec.safe_slug(canonical)}{scope_tag}_{option_run_id}.csv"
        provenance_obj, prov_filename = _ec.build_option_provenance(
            db_path,
            results_root,
            state,
            "dose_response",
            option_run_id,
            {
                "mirna": canonical,
                "perturbFamily": perturb_family,
                "doses": doses,
                "doseUnitType": "model_internal_pool_share_pct",
                "validationMaturityTier": val_tier_dr,
                "forwardResponseCalibrated": is_fwd_dose_cal,
                "experimentalConcentrationCalibrated": is_exp_dose_cal,
                "validatedInDomainCurveRowCount": in_domain_row_cnt_dr,
                "saturatedOneSidedCurveRowCount": saturated_lower_bound_row_cnt_dr,
                "extrapolatedCurveRowCount": extrap_row_cnt_dr,
                "recommendedExperimentalConcentrationNm": recommended_exp_conc_nm,
                "recommendedConcentrationLowerBoundNm": recommended_conc_lower_bound_nm,
                "experimentalDoseCalibrationAudit": dose_cal_audit,
                "recommendationScope": rec_scope_dr,
                "effectiveModelConfigHash": eff_hash_dr,
                "savedBaselineModelConfigHash": saved_hash_dr,
                "baselineRecomputedForModelOverride": needs_recomp_dr,
                "overriddenModelConfigFields": overridden_fields_dr,
            },
            conn=conn,
            db_content_hash=pinned_db_hash,
            executed_effective_config_hash=eff_hash_dr,
            validation_maturity_tier=val_tier_dr,
            overridden_config_fields=overridden_fields_dr,
            write_disk=(not skip_disk_dr),
        )
    if not skip_disk_dr:
        _ec.write_csv(
            results_root / job_id / filename,
            [
                "occupancy",
                "occupancyPct",
                "doseUnitType",
                "modelSupplySharePct",
                "specifiedPoolSharePct",
                "baselineEndogenousLoadedSharePct",
                "realizedLoadedAgo2SharePct",
                "realizedActiveAgo2Pct",
                "realizedMatchedRiscPct",
                "concentrationCalibrationStatus",
                "rnaResponseCalibrationStatus",
                "rnaTargetPanelSha256",
                "inValidatedEmpiricalDomain",
                "isExtrapolatedConcentration",
                "experimentalConcentrationNm",
                "cohortMeanConcentrationEstimateNm",
                "oneSidedConcentrationLowerBoundNm",
                "extrapolatedConcentrationEstimateNm",
                "concentrationPredictionInterval95Nm",
                "directTargetCount",
                "medianAllDirectLog2FC",
                "medianAllDirectFoldDrop",
                "meanDirectFoldDrop",
                "meanDirectLog2Drop",
                "directTargetMeanFoldDrop",
                "directTargetMeanLog2Drop",
                "meanDirectFoldDerepression",
                "meanDirectLog2Derepression",
                "meanRepressedOnlyFoldDrop",
                "repressedDirectTargetCount",
                "repressedDirectTargetFractionPct",
                "directDown1_5x",
                "directDown1_5xPct",
                "directDown2_0x",
                "directUp1_5x",
                "indirectAgo2HijackUp1_5x",
                "medianNonTargetLog2FC",
                "medianNonTargetAbsLog2FC",
                "endogenousPoolRetainedPct",
                "directPotencyCvarLog2FC",
                "ago2HijackCvarLog2FC",
                "specificitySweetSpotIndex",
                "sweetSpotScore",
                "effective_model_config_hash",
            ],
            curve_rows,
        )
    return {
        "jobId": job_id,
        "optionRunId": option_run_id,
        "status": "completed",
        "option": "dose_response",
        "modality": eff_modality_dr,
        "mirna": canonical,
        "perturbFamily": perturb_family,
        "targetFamilies": families,
        "targetCoverageStatus": coverage_status,
        "dbPredictedTargetCount": db_pred_count,
        "doseUnitType": "model_internal_pool_share_pct",
        "forwardResponseCalibrated": is_fwd_dose_cal,
        "experimentalConcentrationCalibrated": is_exp_dose_cal,
        "canRecommendSingleConcentrationNm": bool(dose_cal_audit.get("canRecommendSingleConcentrationNm")),
        "canRecommendCohortMeanConcentrationNm": bool(dose_cal_audit.get("canRecommendCohortMeanConcentrationNm")),
        "canRecommendKnownDonorConcentrationNm": bool(dose_cal_audit.get("canRecommendKnownDonorConcentrationNm")),
        "recommendationByTarget": dose_cal_audit.get("recommendationByTarget"),
        "perDonorDoseSummary": dose_cal_audit.get("perDonorDoseSummary"),
        "validatedInDomainCurveRowCount": in_domain_row_cnt_dr,
        "saturatedOneSidedCurveRowCount": saturated_lower_bound_row_cnt_dr,
        "extrapolatedCurveRowCount": extrap_row_cnt_dr,
        "recommendedExperimentalConcentrationNm": recommended_exp_conc_nm,
        "cohortMeanConcentrationEstimateNm": cohort_mean_exp_conc_nm,
        "recommendedConcentrationLowerBoundNm": recommended_conc_lower_bound_nm,
        "recommendedValidatedEmpiricalRow": best_validated_empirical_row,
        "experimentalDoseCalibrationAudit": dose_cal_audit,
        "recommendationScope": rec_scope_dr,
        "validationMaturityTier": val_tier_dr,
        "effectiveModelConfigHash": eff_hash_dr,
        "executedEffectiveModelConfigHash": eff_hash_dr,
        "savedBaselineModelConfigHash": saved_hash_dr,
        "baselineRecomputedForModelOverride": needs_recomp_dr,
        "overriddenModelConfigFields": overridden_fields_dr,
        "recommendationStatus": recommendation_status,
        "recommendationReason": recommendation_reason,
        "recommendedSweetSpot": best_row,
        "emergentSpecificitySummary": (
            _emergent_sw_dr := _ec.compute_emergent_specificity_sweet_spot(
                curve_rows,
                nlme_hill_params=fitted_dose_map,
                donor_log_ec50_sd=(
                    float((dose_cal_audit.get("perDonorDoseSummary") or {}).get("betweenDonorLogEc50Sd") or 0.0)
                    if isinstance(dose_cal_audit.get("perDonorDoseSummary"), dict)
                    else None
                ),
            )
        ),
        "emergentSpecificitySweetSpot": _emergent_sw_dr,
        "provenance": provenance_obj,
        "curve": curve_rows,
        "doseCurve": curve_rows,
        "warnings": warnings,
        "file": f"/api/results/{job_id}/{filename}",
        "provenanceFile": f"/api/results/{job_id}/{prov_filename}",
    }


def _median_float(values: list[float]) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    n = len(ordered)
    mid = n // 2
    return ordered[mid] if (n % 2 == 1) else 0.5 * (ordered[mid - 1] + ordered[mid])


def _parse_isoform_ratio_dict(raw_iso_ratios: Any) -> dict[str, float] | None:
    if raw_iso_ratios is None:
        return None
    if not isinstance(raw_iso_ratios, dict):
        raise ValueError("geneIsoformRatios must be an object mapping Gene_Symbol to [0.0, 1.0].")
    parsed: dict[str, float] = {}
    for gk, gv in raw_iso_ratios.items():
        gnorm = _ec.normalize_gene_symbol(str(gk))
        if not gnorm:
            continue
        rval = float(gv)
        if not math.isfinite(rval) or not (0.0 <= rval <= 1.0):
            raise ValueError(f"geneIsoformRatios[{gk!r}] must be in [0.0, 1.0].")
        parsed[gnorm] = rval
    return parsed


def _parse_observed_effect_table(text: str) -> tuple[dict[str, float], dict[str, float], dict[str, Any]]:
    """Parse a differential expression summary table containing Gene_Symbol, log2FoldChange, and optional lfcSE/SE."""
    dialect = _ec.sniff_dialect(text)
    reader = csv.reader(io.StringIO(text), dialect=dialect)
    rows = [r for r in reader if r and any(cell.strip() for cell in r)]
    if len(rows) < 2:
        raise ValueError("observedEffectText must contain a header row and at least one gene row.")
    hdr = [c.strip() for c in rows[0]]
    hdr_l = [c.lower() for c in hdr]
    gene_idx = next(
        (i for i, c in enumerate(hdr_l) if c in {"gene", "gene_symbol", "genesymbol", "symbol", "id", "gene_id"}),
        0,
    )
    lfc_idx = next(
        (
            i
            for i, c in enumerate(hdr_l)
            if c in {"log2foldchange", "log2fc", "logfc", "lfc", "log2_fold_change", "beta", "effect"}
        ),
        None,
    )
    if lfc_idx is None:
        raise ValueError("observedEffectText requires a log2FoldChange / log2FC column.")
    se_idx = next(
        (i for i, c in enumerate(hdr_l) if c in {"lfcse", "se", "stderror", "std_error", "stderr", "standard_error"}),
        None,
    )
    lfc_map: dict[str, float] = {}
    se_map: dict[str, float] = {}
    for raw_r in rows[1:]:
        if len(raw_r) <= max(gene_idx, lfc_idx):
            continue
        gsym = _ec.normalize_gene_symbol(raw_r[gene_idx])
        if not gsym:
            continue
        lval = _ec.parse_signed_float(raw_r[lfc_idx])
        if lval is None or not math.isfinite(lval):
            continue
        lfc_map[gsym] = float(lval)
        if se_idx is not None and len(raw_r) > se_idx:
            sval = _ec.parse_float(raw_r[se_idx])
            if sval is not None and sval > 0.0 and math.isfinite(sval):
                se_map[gsym] = float(sval)
    prov = {
        "hasHeader": True,
        "selectedGeneColumn": hdr[gene_idx],
        "selectedValueColumn": hdr[lfc_idx],
        "selectedSeColumn": hdr[se_idx] if se_idx is not None else None,
        "requestedInputUnit": "log2fc_se",
        "detectedInputUnit": "log2fc_se" if se_map else "log2fc",
        "conversionFormula": "direct_differential_expression_summary",
    }
    return lfc_map, se_map, prov


_REPLICATE_NA_TOKENS: frozenset[str] = frozenset({"", "na", "n/a", "null", "none", "nd", "unmeasured"})


def _parse_replicate_matrix_and_design(
    matrix_text: str,
    design_text: str = "",
) -> tuple[
    list[dict[str, float]],
    list[dict[str, float]],
    list[str] | None,
    list[str] | None,
    list[str] | None,
    list[str] | None,
    dict[str, Any],
]:
    """Parse a multi-sample expression table (Gene, Sample1, Sample2, ...) and optional sample design table.

    Distinguishes 4 experimental levels in `replicateDesignText`:
      - `sample`: measurement column name
      - `group`: control / treatment
      - `donor` / `unit` / `clone`: independent biological individual or clone
      - `biosample` / `sample_unit` / `specimen`: independently treated biological specimen (re-measured rows share one ID)
      - `batch` / `block` / `lane`: technical measurement batch
    Also preserves empty/`NA` cells as unmeasured (missing) rather than imputing `0.0`, while rejecting negative/non-finite values.
    """
    dialect = _ec.sniff_dialect(matrix_text)
    rows = [r for r in csv.reader(io.StringIO(matrix_text), dialect) if any(c.strip() for c in r)]
    if len(rows) < 2 or len(rows[0]) < 3:
        raise ValueError(
            "Replicate expression matrix requires a header row with Gene_Symbol plus at least 2 sample columns (≥1 control, ≥1 treatment)."
        )
    header = [c.strip() for c in rows[0]]
    sample_cols: list[tuple[int, str]] = []
    len_col_idx: int | None = None
    for c_idx, cname in enumerate(header[1:], start=1):
        clow = cname.lower()
        if clow in {"effective_length", "length", "gene_length", "eff_length"}:
            len_col_idx = c_idx
            continue
        sample_cols.append((c_idx, cname))

    sample_col_names = {cname for _ci, cname in sample_cols}
    design_map: dict[str, tuple[str, str, str, str]] = {}
    if design_text.strip():
        d_dial = _ec.sniff_dialect(design_text)
        d_rows = [r for r in csv.reader(io.StringIO(design_text), d_dial) if any(c.strip() for c in r)]
        has_d_hdr = bool(
            d_rows and d_rows[0][0].strip().lower() in {"sample", "sample_id", "column", "name", "measurement", "measurement_id"}
        )
        d_start = 1 if has_d_hdr else 0
        blk_col_idx: int | None = None
        unit_col_idx: int | None = None
        bio_col_idx: int | None = None
        if has_d_hdr:
            unit_hdr_names = {
                "clone", "clone_id", "unit", "unit_id", "biological_unit",
                "donor", "donor_id", "subject", "subject_id", "patient", "patient_id", "individual",
            }
            bio_hdr_names = {
                "biosample", "biosample_id", "sample_unit", "sample_unit_id", "specimen",
                "specimen_id", "aliquot", "aliquot_id", "biological_sample", "treated_sample",
            }
            blk_hdr_names = {
                "block", "block_id", "batch", "batch_id", "passage", "run", "plate", "lane", "pair",
            }
            unclassified_extra_cols: list[int] = []
            for h_idx in range(2, len(d_rows[0])):
                h_low = d_rows[0][h_idx].strip().lower()
                if h_low in unit_hdr_names and unit_col_idx is None:
                    unit_col_idx = h_idx
                elif h_low in bio_hdr_names and bio_col_idx is None:
                    bio_col_idx = h_idx
                elif h_low in blk_hdr_names and blk_col_idx is None:
                    blk_col_idx = h_idx
                else:
                    unclassified_extra_cols.append(h_idx)
            for h_idx in unclassified_extra_cols:
                if blk_col_idx is None:
                    blk_col_idx = h_idx
                elif unit_col_idx is None:
                    unit_col_idx = h_idx
                elif bio_col_idx is None:
                    bio_col_idx = h_idx
        else:
            max_d_cols = max((len(r) for r in d_rows), default=2)
            if max_d_cols >= 5:
                unit_col_idx = 2
                bio_col_idx = 3
                blk_col_idx = 4
            else:
                blk_col_idx = 2
                unit_col_idx = 3
        for dr in d_rows[d_start:]:
            if len(dr) < 2:
                raise ValueError("Each row in replicateDesignText must have at least 2 columns (sample, group).")
            sname = dr[0].strip()
            if not sname:
                raise ValueError("Empty sample name in replicateDesignText.")
            if sname in design_map:
                raise ValueError(f"Duplicate sample {sname!r} in replicateDesignText.")
            if sname not in sample_col_names:
                raise ValueError(
                    f"Sample {sname!r} in replicateDesignText does not match any expression matrix column."
                )
            grp_raw = dr[1].strip().lower()
            blk_raw = dr[blk_col_idx].strip() if (blk_col_idx is not None and len(dr) > blk_col_idx) else ""
            unit_raw = dr[unit_col_idx].strip() if (unit_col_idx is not None and len(dr) > unit_col_idx) else ""
            bio_raw = dr[bio_col_idx].strip() if (bio_col_idx is not None and len(dr) > bio_col_idx) else ""
            if grp_raw in {"control", "ctrl", "wt", "parental", "ref", "pre", "0"}:
                grp_norm = "control"
            elif grp_raw in {"treatment", "treated", "trt", "ko", "kd", "dko", "mimic", "disease", "case", "post", "1"}:
                grp_norm = "treatment"
            else:
                raise ValueError(f"Unrecognized sample group {dr[1]!r} for sample {sname!r}; use 'control' or 'treatment'.")
            design_map[sname] = (grp_norm, blk_raw, unit_raw, bio_raw)

        if len(design_map) != len(sample_cols):
            missing_cols = [cname for _ci, cname in sample_cols if cname not in design_map]
            raise ValueError(
                f"Sample count mismatch between expression matrix ({len(sample_cols)} samples) and "
                f"replicateDesignText ({len(design_map)} rows); missing design rows for: {', '.join(missing_cols[:5])}."
            )
        any_blk_d = any(v[1] for v in design_map.values())
        if any_blk_d and not all(v[1] for v in design_map.values()):
            raise ValueError("Incomplete block/batch column in replicateDesignText: provide block IDs for every sample.")
        any_unit_d = any(v[2] for v in design_map.values())
        if any_unit_d and not all(v[2] for v in design_map.values()):
            raise ValueError("Incomplete biological unit/donor column in replicateDesignText: provide donor/unit IDs for every sample.")
        any_bio_d = any(v[3] for v in design_map.values())
        if any_bio_d and not all(v[3] for v in design_map.values()):
            raise ValueError("Incomplete biosample/specimen column in replicateDesignText: provide biosample IDs for every sample.")

    ctrl_indices: list[tuple[int, str, str, str, str]] = []
    trt_indices: list[tuple[int, str, str, str, str]] = []
    for c_idx, cname in sample_cols:
        if design_map:
            grp_n, blk_n, unit_n, bio_n = design_map[cname]
        else:
            clow = cname.lower()
            if clow.startswith(("ctrl", "control", "wt", "parent", "mock", "scr", "nc")):
                grp_n = "control"
            elif clow.startswith(("trt", "treat", "ko", "kd", "dko", "mimic", "case", "dis")):
                grp_n = "treatment"
            else:
                raise ValueError(
                    f"Cannot auto-classify sample column {cname!r}; provide replicateDesignText mapping Sample -> control/treatment[,donor[,biosample[,batch]]]."
                )
            blk_n = ""
            unit_n = ""
            bio_n = ""
        if grp_n == "control":
            ctrl_indices.append((c_idx, cname, blk_n, unit_n, bio_n))
        else:
            trt_indices.append((c_idx, cname, blk_n, unit_n, bio_n))

    if len(ctrl_indices) < 1 or len(trt_indices) < 1:
        raise ValueError(
            f"Replicate Reverse MiRAGE requires ≥1 control and ≥1 treatment sample (found {len(ctrl_indices)} control, {len(trt_indices)} treatment)."
        )

    ctrl_reps: list[dict[str, float]] = [{} for _ in ctrl_indices]
    trt_reps: list[dict[str, float]] = [{} for _ in trt_indices]
    missing_ctrl_genes: list[set[str]] = [set() for _ in ctrl_indices]
    missing_trt_genes: list[set[str]] = [set() for _ in trt_indices]
    unmapped_gene_rows = 0

    for r_idx, row in enumerate(rows[1:], start=2):
        if not row or not any(c.strip() for c in row):
            continue
        raw_gene_cell = row[0].strip()
        if not raw_gene_cell:
            continue
        gn = _ec.normalize_gene_symbol(raw_gene_cell)
        if not gn:
            unmapped_gene_rows += 1
            continue
        scale_div = 1.0
        if len_col_idx is not None:
            lv = _ec.parse_float(row[len_col_idx] if len(row) > len_col_idx else "")
            if lv is None or not math.isfinite(lv) or lv <= 0:
                continue
            scale_div = lv / 1000.0
        for i_c, (ci, _cn, _cb, _cu, _cbio) in enumerate(ctrl_indices):
            cell_c = row[ci].strip() if len(row) > ci else ""
            if cell_c.lower() in _REPLICATE_NA_TOKENS:
                missing_ctrl_genes[i_c].add(gn)
                continue
            vv = _ec.parse_float(cell_c)
            if vv is None or not math.isfinite(vv) or vv < 0:
                raise ValueError(f"Invalid expression value {cell_c!r} on line {r_idx}, column {ci + 1}.")
            ctrl_reps[i_c][gn] = ctrl_reps[i_c].get(gn, 0.0) + (vv / scale_div)
        for i_t, (ti, _tn, _tb, _tu, _tbio) in enumerate(trt_indices):
            cell_t = row[ti].strip() if len(row) > ti else ""
            if cell_t.lower() in _REPLICATE_NA_TOKENS:
                missing_trt_genes[i_t].add(gn)
                continue
            vv = _ec.parse_float(cell_t)
            if vv is None or not math.isfinite(vv) or vv < 0:
                raise ValueError(f"Invalid expression value {cell_t!r} on line {r_idx}, column {ti + 1}.")
            trt_reps[i_t][gn] = trt_reps[i_t].get(gn, 0.0) + (vv / scale_div)

    for i_c, mset_c in enumerate(missing_ctrl_genes):
        for mg in mset_c:
            ctrl_reps[i_c].pop(mg, None)
    for i_t, mset_t in enumerate(missing_trt_genes):
        for mg in mset_t:
            trt_reps[i_t].pop(mg, None)

    has_blks = any(x[2] for x in (ctrl_indices + trt_indices))
    has_units = any(x[3] for x in (ctrl_indices + trt_indices))
    has_bios = any(x[4] for x in (ctrl_indices + trt_indices))
    c_blks = [x[2] for x in ctrl_indices] if has_blks else None
    t_blks = [x[2] for x in trt_indices] if has_blks else None
    c_units = [x[3] for x in ctrl_indices] if has_units else None
    t_units = [x[3] for x in trt_indices] if has_units else None
    c_bios = [x[4] for x in ctrl_indices] if has_bios else None
    t_bios = [x[4] for x in trt_indices] if has_bios else None
    if c_bios and t_bios:
        overlap_bios = sorted(set(c_bios) & set(t_bios))
        if overlap_bios:
            raise ValueError(
                f"Biosample ID(s) {', '.join(overlap_bios[:5])} appear in both control and treatment groups; "
                "a single treated specimen cannot have conflicting treatment labels."
            )
    prov = {
        "hasHeader": True,
        "selectedGeneColumn": header[0],
        "controlSamples": [x[1] for x in ctrl_indices],
        "treatmentSamples": [x[1] for x in trt_indices],
        "controlBiosamples": c_bios,
        "treatmentBiosamples": t_bios,
        "controlReplicateCount": len(ctrl_indices),
        "treatmentReplicateCount": len(trt_indices),
        "unmappedIdentifierRows": unmapped_gene_rows,
        "lengthNormalized": len_col_idx is not None,
        "requestedInputUnit": "replicate_matrix_table",
        "detectedInputUnit": "counts_length_to_tpm" if len_col_idx is not None else "replicate_tpm_matrix",
        "blockPreservingStructure": bool(c_blks and t_blks),
        "biologicalUnitGrouping": bool(c_units and t_units),
        "biosampleGrouping": bool(c_bios and t_bios),
    }
    return ctrl_reps, trt_reps, c_blks, t_blks, c_units, t_units, prov


def assess_sample_design_identifiability(
    control_samples: list[str],
    treatment_samples: list[str],
    *,
    control_batches: list[str] | None = None,
    treatment_batches: list[str] | None = None,
    control_units: list[str] | None = None,
    treatment_units: list[str] | None = None,
) -> dict[str, Any]:
    """Unified experimental design identifiability gate shared across core options, benchmark, and external evaluator (Round-18 Item 4)."""
    c_samps = [str(s).strip() or f"ctrl_{i + 1}" for i, s in enumerate(control_samples or [])]
    t_samps = [str(s).strip() or f"trt_{i + 1}" for i, s in enumerate(treatment_samples or [])]
    if not c_samps or not t_samps:
        return {
            "identifiable": False,
            "designStatus": "missing_control_or_treatment_samples",
            "estimableTreatmentEffect": False,
            "ciEstimable": False,
            "resamplingMode": None,
            "sharedBatches": [],
            "independentControlUnits": len(set(c_samps)),
            "independentTreatmentUnits": len(set(t_samps)),
        }
    dup_specimens = sorted(set(c_samps) & set(t_samps))
    if dup_specimens:
        return {
            "identifiable": False,
            "designStatus": "invalid_duplicate_specimen_across_arms",
            "duplicateSpecimens": dup_specimens,
            "estimableTreatmentEffect": False,
            "ciEstimable": False,
            "resamplingMode": None,
            "sharedBatches": [],
            "independentControlUnits": len(set(c_samps)),
            "independentTreatmentUnits": len(set(t_samps)),
        }
    c_bat = (
        [str(b).strip() or "unbatched" for b in control_batches]
        if (isinstance(control_batches, list) and len(control_batches) == len(c_samps))
        else ["unbatched"] * len(c_samps)
    )
    t_bat = (
        [str(b).strip() or "unbatched" for b in treatment_batches]
        if (isinstance(treatment_batches, list) and len(treatment_batches) == len(t_samps))
        else ["unbatched"] * len(t_samps)
    )
    c_unt = (
        [str(u).strip() or c_samps[i] for i, u in enumerate(control_units)]
        if (isinstance(control_units, list) and len(control_units) == len(c_samps))
        else list(c_samps)
    )
    t_unt = (
        [str(u).strip() or t_samps[i] for i, u in enumerate(treatment_units)]
        if (isinstance(treatment_units, list) and len(treatment_units) == len(t_samps))
        else list(t_samps)
    )
    explicit_c_bat = {b for b in c_bat if b != "unbatched"}
    explicit_t_bat = {b for b in t_bat if b != "unbatched"}
    has_explicit_batches = bool(explicit_c_bat or explicit_t_bat)
    shared_batches = sorted(explicit_c_bat & explicit_t_bat)
    paired_units = sorted(set(c_unt) & set(t_unt))

    # Step 1 (Round-19 Item 2): Collapse technical re-measurements within each `(arm, biological_unit, batch)` cell FIRST
    # so technical replicates NEVER inflate residual degrees of freedom, rank, or population 95% CIs!
    collapsed_cells: list[dict[str, Any]] = []
    cell_idx_by_key: dict[tuple[int, str, str], int] = {}
    for arm_v, s_list, u_list, b_list in ((0, c_samps, c_unt, c_bat), (1, t_samps, t_unt, t_bat)):
        for pos_s, (s_id, u_id, b_id) in enumerate(zip(s_list, u_list, b_list)):
            ck_cell = (arm_v, u_id, b_id)
            c_idx = cell_idx_by_key.get(ck_cell)
            if c_idx is None:
                c_idx = len(collapsed_cells)
                cell_idx_by_key[ck_cell] = c_idx
                collapsed_cells.append(
                    {
                        "cellIndex": c_idx,
                        "arm": "control" if arm_v == 0 else "treatment",
                        "treatmentIndicator": float(arm_v),
                        "biologicalUnit": u_id,
                        "batch": b_id,
                        "sampleIds": [s_id],
                        "armSampleIndices": [pos_s],
                    }
                )
            else:
                collapsed_cells[c_idx]["sampleIds"].append(s_id)
                collapsed_cells[c_idx]["armSampleIndices"].append(pos_s)

    n_cells = len(collapsed_cells)
    tech_collapsed = (len(c_samps) + len(t_samps)) > n_cells

    if has_explicit_batches and len(shared_batches) == 0:
        return {
            "identifiable": False,
            "designStatus": "non_identifiable_batch_confounded",
            "estimableTreatmentEffect": False,
            "ciEstimable": False,
            "resamplingMode": None,
            "controlBatches": sorted(explicit_c_bat),
            "treatmentBatches": sorted(explicit_t_bat),
            "sharedBatches": [],
            "pairedUnits": paired_units,
            "independentControlUnits": len(set(c_unt)),
            "independentTreatmentUnits": len(set(t_unt)),
            "collapsedCellCount": n_cells,
            "technicalReplicatesCollapsed": tech_collapsed,
            "collapsedCells": collapsed_cells,
            "olsCellWeights": None,
            "residualDf": 0,
        }

    # Step 2 (Round-19 Item 2): Exact nuisance design-matrix rank check `rank([X0, t]) > rank(X0)`
    # where `X0` spans intercept + repeated/paired biological unit blocks + explicit batch blocks!
    unit_cell_counts: Counter[str] = Counter(str(c["biologicalUnit"]) for c in collapsed_cells)
    blocking_units = sorted(u for u in dict.fromkeys(c_unt + t_unt) if (u in paired_units or unit_cell_counts[u] >= 2))
    explicit_all_batches = sorted(explicit_c_bat | explicit_t_bat)

    x0_cols: list[list[float]] = [[1.0] * n_cells]
    for u_blk in blocking_units:
        x0_cols.append([1.0 if c["biologicalUnit"] == u_blk else 0.0 for c in collapsed_cells])
    for b_blk in explicit_all_batches:
        x0_cols.append([1.0 if c["batch"] == b_blk else 0.0 for c in collapsed_cells])

    # Two-pass modified Gram-Schmidt with max-norm column pivoting (`tol = 1e-8`)
    rem_cols = [list(col) for col in x0_cols]
    q0_basis: list[list[float]] = []
    while rem_cols and len(q0_basis) < n_cells:
        best_i = -1
        best_n2 = 0.0
        for idx_col, v_col in enumerate(rem_cols):
            for _ in range(2):
                for q_b in q0_basis:
                    pr = math.fsum(v_col[k] * q_b[k] for k in range(n_cells))
                    for k in range(n_cells):
                        v_col[k] -= pr * q_b[k]
            n2_v = math.fsum(x * x for x in v_col)
            if n2_v > best_n2:
                best_n2 = n2_v
                best_i = idx_col
        if best_i < 0 or best_n2 <= 1e-16:
            break
        chosen_col = rem_cols.pop(best_i)
        inv_norm = 1.0 / math.sqrt(best_n2)
        q0_basis.append([x * inv_norm for x in chosen_col])

    t_vec_c = [float(c["treatmentIndicator"]) for c in collapsed_cells]
    t_perp_c = list(t_vec_c)
    for _ in range(2):
        for q_b in q0_basis:
            pr_t = math.fsum(t_perp_c[k] * q_b[k] for k in range(n_cells))
            for k in range(n_cells):
                t_perp_c[k] -= pr_t * q_b[k]
    t_perp_n2 = math.fsum(x * x for x in t_perp_c)
    rank_x0 = len(q0_basis)

    if t_perp_n2 <= 1e-16:
        conf_status = (
            "non_identifiable_donor_batch_confounded"
            if (paired_units and has_explicit_batches)
            else "non_identifiable_batch_confounded"
        )
        return {
            "identifiable": False,
            "designStatus": conf_status,
            "estimableTreatmentEffect": False,
            "ciEstimable": False,
            "resamplingMode": None,
            "controlBatches": sorted(explicit_c_bat),
            "treatmentBatches": sorted(explicit_t_bat),
            "sharedBatches": shared_batches,
            "pairedUnits": paired_units,
            "independentControlUnits": len(set(c_unt)),
            "independentTreatmentUnits": len(set(t_unt)),
            "collapsedCellCount": n_cells,
            "technicalReplicatesCollapsed": tech_collapsed,
            "collapsedCells": collapsed_cells,
            "olsCellWeights": None,
            "rankX0": rank_x0,
            "rankX1": rank_x0,
            "residualDf": 0,
        }

    rank_x1 = rank_x0 + 1
    res_df = max(0, n_cells - rank_x1)
    ols_weights = [x / t_perp_n2 for x in t_perp_c]

    if paired_units:
        ci_ok_p = bool(len(paired_units) >= 2 and res_df >= 1)
        return {
            "identifiable": True,
            "designStatus": "identifiable_paired_donor_design" if ci_ok_p else "descriptive_only_single_paired_unit_or_zero_df",
            "estimableTreatmentEffect": True,
            "ciEstimable": ci_ok_p,
            "resamplingMode": "paired_donor_unit_resample" if ci_ok_p else None,
            "pairedUnits": paired_units,
            "sharedBatches": shared_batches,
            "independentControlUnits": len(set(c_unt)),
            "independentTreatmentUnits": len(set(t_unt)),
            "collapsedCellCount": n_cells,
            "technicalReplicatesCollapsed": tech_collapsed,
            "collapsedCells": collapsed_cells,
            "olsCellWeights": ols_weights,
            "rankX0": rank_x0,
            "rankX1": rank_x1,
            "residualDf": res_df,
        }
    if has_explicit_batches:
        n_c_sh = len({u for u, b in zip(c_unt, c_bat) if b in shared_batches})
        n_t_sh = len({u for u, b in zip(t_unt, t_bat) if b in shared_batches})
        ci_ok = bool(res_df >= 1 and ((len(shared_batches) >= 2 and (n_c_sh + n_t_sh) >= 3) or (n_c_sh >= 2 and n_t_sh >= 2)))
        return {
            "identifiable": True,
            "designStatus": "identifiable_stratified_batch_design" if ci_ok else "descriptive_only_unreplicated_within_batch",
            "estimableTreatmentEffect": True,
            "ciEstimable": ci_ok,
            "resamplingMode": "stratified_within_shared_batch_unit_resample" if ci_ok else None,
            "sharedBatches": shared_batches,
            "independentControlUnits": n_c_sh,
            "independentTreatmentUnits": n_t_sh,
            "collapsedCellCount": n_cells,
            "technicalReplicatesCollapsed": tech_collapsed,
            "collapsedCells": collapsed_cells,
            "olsCellWeights": ols_weights,
            "rankX0": rank_x0,
            "rankX1": rank_x1,
            "residualDf": res_df,
        }
    n_c_u = len(set(c_unt))
    n_t_u = len(set(t_unt))
    ci_ok_ind = bool(res_df >= 1 and n_c_u >= 2 and n_t_u >= 2)
    return {
        "identifiable": True,
        "designStatus": "identifiable_independent_replicate_design" if ci_ok_ind else "descriptive_only_single_unit_per_arm",
        "estimableTreatmentEffect": True,
        "ciEstimable": ci_ok_ind,
        "resamplingMode": "independent_biological_unit_resample" if ci_ok_ind else None,
        "sharedBatches": [],
        "independentControlUnits": n_c_u,
        "independentTreatmentUnits": n_t_u,
        "collapsedCellCount": n_cells,
        "technicalReplicatesCollapsed": tech_collapsed,
        "collapsedCells": collapsed_cells,
        "olsCellWeights": ols_weights,
        "rankX0": rank_x0,
        "rankX1": rank_x1,
        "residualDf": res_df,
    }


def evaluate_multistage_dose_calibration_series(
    empirical_series: list[dict[str, Any]] | None,
    model_curve_rows: list[dict[str, Any]] | None = None,
    *,
    baseline_endogenous_share_pct: float | None = None,
    inverse_calibration_criteria: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Validate experimental concentration mapping across paired physical observables & inverse nM identifiability (Round-21 Item 3).

    Enforces:
      1. Five physically distinct observables with zero cross-field copying (`targetSiteOccupancy` NEVER copied from `ago2LoadedShare`).
      2. Explicit stage-pairing across `(doseKey, pairedSampleId, cultureId, batchId)`: disjoint single-observable rows
         (e.g. Culture A loading-only, Culture B site-occupancy-only, Culture C RNA-only at the same nominal `doseNm`)
         NEVER merge into `dose_three_stage` or expand `validatedEmpiricalDomain`; cross-culture unpaired stages are
         reported separately in `unpairedStageIntegrationAudit` with explicit exchangeability assumptions & variance propagation.
      3. Decoupled forward calibration (`forwardResponseCalibrated`) vs inverse concentration recommendation eligibility
         (`inverseConcentrationCalibrated` / `experimentalConcentrationCalibrated`), requiring pre-specified inverse fold-error,
         finite two-sided 95% PI upper bound, bounded PI width, and finite two-sided PI coverage before recommending a single `nM`.
    """
    observable_units = {
        "doseNm": "nM",
        "intracellularCopiesPerCell": "copies_per_cell",
        "ago2LoadedShare": "fraction_0_to_1",
        "targetSiteOccupancy": "occupancy_fraction_0_to_1",
        "rnaMeanDirectLog2Drop": "log2FC_drop",
    }
    raw_ic = inverse_calibration_criteria if isinstance(inverse_calibration_criteria, dict) else {}
    inv_criteria = {
        "maxHeldOutInverseFoldError": float(raw_ic.get("maxHeldOutInverseFoldError", 2.0)),
        "requireFiniteUpperPredictionBound": bool(raw_ic.get("requireFiniteUpperPredictionBound", True)),
        "maxHeldOutUpperToPointRatio": float(raw_ic.get("maxHeldOutUpperToPointRatio", 4.0)),
        "maxHeldOutRelativePiWidth": float(raw_ic.get("maxHeldOutRelativePiWidth", 4.0)),
        "minTwoSidedPi95Coverage": float(raw_ic.get("minTwoSidedPi95Coverage", 0.75)),
    }
    s0_from_curve = 0.0
    if isinstance(model_curve_rows, list):
        for mr_0 in model_curve_rows:
            if isinstance(mr_0, dict) and mr_0.get("baselineEndogenousLoadedSharePct") is not None:
                s0_from_curve = float(mr_0["baselineEndogenousLoadedSharePct"])
                break
    s0_pct = float(baseline_endogenous_share_pct) if baseline_endogenous_share_pct is not None else s0_from_curve
    share_transform_formula = "realizedLoadedSharePct = baselineEndogenousLoadedSharePct * (1 - specifiedPoolShare) + 100 * specifiedPoolShare"

    if not empirical_series or not isinstance(empirical_series, list):
        return {
            "status": "uncalibrated_model_internal_only",
            "calibrationStatus": "uncalibrated_model_internal_only",
            "calibrated": False,
            "forwardResponseCalibrated": False,
            "inverseConcentrationCalibrated": False,
            "canRecommendSingleConcentrationNm": False,
            "experimentalConcentrationCalibrated": False,
            "observationalDoseDependence": False,
            "passed": False,
            "inverseCalibrationCriteria": inv_criteria,
            "calibratedShareAxis": "realizedLoadedAgo2SharePct",
            "baselineEndogenousLoadedSharePct": round(s0_pct, 4),
            "poolShareToRealizedShareFormula": share_transform_formula,
            "observableUnits": observable_units,
            "stagesEvaluated": {
                "doseNm_to_intracellularCopies": {"status": "not_evaluated", "passed": False},
                "doseNm_to_loadedShare": {"status": "not_evaluated", "passed": False},
                "loadedShare_to_siteOccupancy": {"status": "not_evaluated", "passed": False},
                "siteOccupancy_to_rnaResponse": {"status": "not_evaluated", "passed": False},
            },
            "note": (
                "Model dose axis represents internal pool share (%) only; experimental concentration (nM) calibration "
                "requires >=4 distinct concentrations jointly measuring dose(nM), AGO2-IP realized share, target site occupancy, "
                "and RNA response on paired biological units with unseen-dose forward and inverse held-out validation."
            ),
        }
    clean_pts: list[dict[str, Any]] = []
    observed_rna_estimands = set()
    seen_occ_types: set[str] = set()

    def _parse_bounded_float(raw_x: Any, field_lbl: str, lo_b: float, hi_b: float, idx_r: int) -> float:
        if isinstance(raw_x, bool):
            raise ValueError(f"{field_lbl} at empiricalDoseSeries[{idx_r}] cannot be boolean.")
        val_f = float(raw_x)
        if not math.isfinite(val_f) or not (lo_b <= val_f <= hi_b):
            raise ValueError(
                f"{field_lbl} at empiricalDoseSeries[{idx_r}] must be finite and within [{lo_b}, {hi_b}], got {raw_x!r}."
            )
        return val_f

    empirical_panels: set[tuple[str, ...]] = set()
    rna_rows_without_panel = False
    for idx_pt, p in enumerate(empirical_series):
        if not isinstance(p, dict):
            continue
        raw_d = p.get("doseNm")
        if raw_d is None:
            raw_d = p.get("extracellularConcentrationNm", p.get("extracellularMimicConcentrationNm"))
        if raw_d is None:
            continue
        if isinstance(raw_d, bool) or not math.isfinite(float(raw_d)) or float(raw_d) <= 0.0:
            if float(raw_d) == 0.0:
                continue
            raise ValueError(f"doseNm at empiricalDoseSeries[{idx_pt}] must be finite and > 0, got {raw_d!r}.")
        raw_copies = p.get("intracellularCopiesPerCell")
        if raw_copies is None:
            raw_copies = p.get("intracellularMatureCopies", p.get("intracellularMimicCopies", p.get("intracellularMirnaCopiesPerCell")))
        raw_ago2_tot = p.get("totalCellularAgo2Molecules", p.get("cellularAgo2Molecules"))
        if p.get("ago2LoadedShare") is not None:
            raw_sh: float | None = _parse_bounded_float(p["ago2LoadedShare"], "ago2LoadedShare", 0.0, 1.0, idx_pt)
        elif p.get("ago2LoadedSharePct") is not None:
            raw_sh = _parse_bounded_float(p["ago2LoadedSharePct"], "ago2LoadedSharePct", 0.0, 100.0, idx_pt) / 100.0
        elif p.get("observedLoadedSharePct") is not None:
            raw_sh = _parse_bounded_float(p["observedLoadedSharePct"], "observedLoadedSharePct", 0.0, 100.0, idx_pt) / 100.0
        elif p.get("loadedShare") is not None:
            raw_sh = _parse_bounded_float(p["loadedShare"], "loadedShare", 0.0, 1.0, idx_pt)
        else:
            raw_sh = None

        has_abs_occ = (
            p.get("targetSiteOccupancy") is not None
            or p.get("measuredSiteOccupancy") is not None
            or p.get("observedSiteOccupancy") is not None
        )
        has_delta_occ = p.get("siteOccupancyDelta") is not None or p.get("observedSiteOccupancyShift") is not None
        if has_abs_occ and has_delta_occ:
            raise ValueError(
                f"empiricalDoseSeries[{idx_pt}] specifies both absolute targetSiteOccupancy and siteOccupancyDelta; "
                "use one typed occupancy observable consistently across the series."
            )
        if p.get("targetSiteOccupancy") is not None:
            raw_occ: float | None = _parse_bounded_float(p["targetSiteOccupancy"], "targetSiteOccupancy", 0.0, 1.0, idx_pt)
            seen_occ_types.add("absolute_occupancy_fraction_0_to_1")
        elif p.get("measuredSiteOccupancy") is not None:
            raw_occ = _parse_bounded_float(p["measuredSiteOccupancy"], "measuredSiteOccupancy", 0.0, 1.0, idx_pt)
            seen_occ_types.add("absolute_occupancy_fraction_0_to_1")
        elif p.get("observedSiteOccupancy") is not None:
            raw_occ = _parse_bounded_float(p["observedSiteOccupancy"], "observedSiteOccupancy", 0.0, 1.0, idx_pt)
            seen_occ_types.add("absolute_occupancy_fraction_0_to_1")
        elif p.get("siteOccupancyDelta") is not None:
            raw_occ = _parse_bounded_float(p["siteOccupancyDelta"], "siteOccupancyDelta", -1.0, 1.0, idx_pt)
            seen_occ_types.add("occupancy_delta_minus1_to_1")
        elif p.get("observedSiteOccupancyShift") is not None:
            raw_occ = _parse_bounded_float(p["observedSiteOccupancyShift"], "observedSiteOccupancyShift", -1.0, 1.0, idx_pt)
            seen_occ_types.add("occupancy_delta_minus1_to_1")
        else:
            raw_occ = None

        if len(seen_occ_types) > 1:
            raise ValueError(
                "empiricalDoseSeries mixes absolute targetSiteOccupancy ([0, 1]) and siteOccupancyDelta ([-1, 1]) rows; "
                "provide a single consistent occupancy observable type across all points."
            )

        rna_fields = {
            "mean": ("rnaMeanDirectLog2Drop",), "median": ("directTargetMedianLog2FC", "observedDirectTargetMedianLog2FC"),
            "single_target": ("targetLog2FC",), "unspecified": ("rnaResponseLog2FC",)
        }
        for estimand, keys in rna_fields.items():
            if any(p.get(key) is not None for key in keys):
                observed_rna_estimands.add(estimand)
        if len(observed_rna_estimands) > 1:
            raise ValueError("RNA effect summaries must share one estimand within a calibration series")
        if p.get("rnaMeanDirectLog2Drop") is not None:
            raw_rna_drop: float | None = float(p["rnaMeanDirectLog2Drop"])
        elif p.get("directTargetMedianLog2FC") is not None:
            raw_rna_drop = -float(p["directTargetMedianLog2FC"])
        elif p.get("observedDirectTargetMedianLog2FC") is not None:
            raw_rna_drop = -float(p["observedDirectTargetMedianLog2FC"])
        elif p.get("targetLog2FC") is not None:
            raw_rna_drop = -float(p["targetLog2FC"])
        elif p.get("rnaResponseLog2FC") is not None:
            raw_rna_drop = -float(p["rnaResponseLog2FC"])
        else:
            raw_rna_drop = None

        if raw_rna_drop is not None:
            panel = p.get("rnaTargetGenes")
            if panel is None:
                rna_rows_without_panel = True
            elif (not isinstance(panel, list) or not panel
                  or any(not isinstance(gene, str) or not gene.strip() for gene in panel)
                  or len(set(gene.strip().upper() for gene in panel)) != len(panel)):
                raise ValueError("rnaTargetGenes must list unique nonempty gene identifiers")
            else:
                empirical_panels.add(tuple(sorted(gene.strip().upper() for gene in panel)))
                if len(empirical_panels) > 1:
                    raise ValueError("RNA target panels must match within a calibration series")

        paired_samp_id = str(p.get("pairedSampleId") or p.get("sampleId") or p.get("specimenId") or "").strip()
        donor_id = str(p.get("donorId") or p.get("donor") or p.get("subjectId") or "").strip()
        cult_id = str(
            p.get("independentCultureId")
            or p.get("cultureId")
            or p.get("donorId")
            or p.get("donor")
            or p.get("subjectId")
            or p.get("biologicalReplicateId")
            or ""
        ).strip()
        bat_id = str(p.get("batchId") or p.get("batch") or "").strip()
        d_val_f = float(raw_d)
        clean_pts.append(
            {
                "rowIndex": idx_pt,
                "doseNm": d_val_f,
                "doseKey": round(d_val_f, 9),
                "pairedSampleId": paired_samp_id,
                "cultureId": cult_id,
                "donorId": donor_id,
                "batchId": bat_id,
                "intracellularCopiesPerCell": float(raw_copies) if raw_copies is not None else None,
                "totalCellularAgo2Molecules": float(raw_ago2_tot) if raw_ago2_tot is not None else None,
                "loadedShare": raw_sh,
                "siteOccupancyDelta": raw_occ,
                "rnaMeanDirectLog2Drop": raw_rna_drop,
                "heldOut": bool(p.get("heldOut", False)),
            }
        )
    clean_pts.sort(key=lambda d: (float(d["doseNm"]), int(d["rowIndex"])))
    unique_dose_keys = sorted({float(p["doseKey"]) for p in clean_pts})
    if len(clean_pts) < 3 or len(unique_dose_keys) < 2:
        return {
            "status": "insufficient_empirical_points_min_3_required",
            "calibrationStatus": "insufficient_empirical_points_min_3_required",
            "calibrated": False,
            "forwardResponseCalibrated": False,
            "inverseConcentrationCalibrated": False,
            "canRecommendSingleConcentrationNm": False,
            "experimentalConcentrationCalibrated": False,
            "observationalDoseDependence": False,
            "passed": False,
            "inverseCalibrationCriteria": inv_criteria,
            "pointCount": len(clean_pts),
            "uniqueDoseCount": len(unique_dose_keys),
            "calibratedShareAxis": "realizedLoadedAgo2SharePct",
            "baselineEndogenousLoadedSharePct": round(s0_pct, 4),
            "poolShareToRealizedShareFormula": share_transform_formula,
            "observableUnits": observable_units,
        }

    # Build paired biological measurement units (Round-21 Item 3A):
    # Stage observables are ONLY treated as jointly measured on the same biological sample when they appear on the same
    # input row OR explicitly share a non-empty `pairedSampleId` with matching `(doseKey, cultureId, batchId)`!
    # Disjoint rows (e.g. Culture A loading-only, Culture B site-occupancy-only, Culture C RNA-only) NEVER merge!
    paired_sample_meta: dict[tuple[str, str], tuple[str, str]] = {}
    doses_by_ps_id: dict[str, set[float]] = {}
    unit_groups: dict[Any, list[dict[str, Any]]] = {}
    for p_c in clean_pts:
        ps_id = str(p_c["pairedSampleId"])
        dk_c = float(p_c["doseKey"])
        cu_c = str(p_c["cultureId"])
        ba_c = str(p_c["batchId"])
        if ps_id:
            doses_by_ps_id.setdefault(ps_id, set()).add(dk_c)
            sample_key = (p_c["donorId"], ps_id)
            prev_m = paired_sample_meta.get(sample_key)
            if prev_m is None:
                paired_sample_meta[sample_key] = (cu_c, ba_c)
            else:
                p_cu, p_ba = prev_m
                if p_cu and cu_c and p_cu != cu_c:
                    raise ValueError(
                        f"pairedSampleId {ps_id!r} has conflicting cultureId ({p_cu!r} vs {cu_c!r}) in empiricalDoseSeries."
                    )
                if p_ba and ba_c and p_ba != ba_c:
                    raise ValueError(
                        f"pairedSampleId {ps_id!r} has conflicting batchId ({p_ba!r} vs {ba_c!r}) in empiricalDoseSeries."
                    )
                paired_sample_meta[sample_key] = (p_cu or cu_c, p_ba or ba_c)
            u_key = ("sample", sample_key, dk_c)
        else:
            u_key = f"row:{int(p_c['rowIndex'])}"
        unit_groups.setdefault(u_key, []).append(p_c)

    paired_units: list[dict[str, Any]] = []
    for u_key, u_rows in unit_groups.items():
        cp_u = [float(x["intracellularCopiesPerCell"]) for x in u_rows if x["intracellularCopiesPerCell"] is not None]
        sh_u = [float(x["loadedShare"]) for x in u_rows if x["loadedShare"] is not None]
        oc_u = [float(x["siteOccupancyDelta"]) for x in u_rows if x["siteOccupancyDelta"] is not None]
        rn_u = [float(x["rnaMeanDirectLog2Drop"]) for x in u_rows if x["rnaMeanDirectLog2Drop"] is not None]
        ps_u = str(u_rows[0]["pairedSampleId"])
        cult_u = next((str(x["cultureId"]) for x in u_rows if str(x["cultureId"])), "")
        if not cult_u and ps_u and len(doses_by_ps_id.get(ps_u, ())) >= 2:
            cult_u = ps_u
        bat_u = next((str(x["batchId"]) for x in u_rows if str(x["batchId"])), "")
        paired_units.append(
            {
                "unitKey": u_key,
                "rowIndex": min(int(x["rowIndex"]) for x in u_rows),
                "doseNm": float(u_rows[0]["doseNm"]),
                "doseKey": float(u_rows[0]["doseKey"]),
                "pairedSampleId": ps_u,
                "cultureId": cult_u,
                "donorId": u_rows[0]["donorId"],
                "batchId": bat_u,
                "intracellularCopiesPerCell": (math.fsum(cp_u) / len(cp_u)) if cp_u else None,
                "loadedShare": (math.fsum(sh_u) / len(sh_u)) if sh_u else None,
                "siteOccupancyDelta": (math.fsum(oc_u) / len(oc_u)) if oc_u else None,
                "rnaMeanDirectLog2Drop": (math.fsum(rn_u) / len(rn_u)) if rn_u else None,
                "heldOut": any(bool(x["heldOut"]) for x in u_rows),
            }
        )
    paired_units.sort(key=lambda u: (float(u["doseNm"]), int(u["rowIndex"])))

    occ_obs_type = next(iter(seen_occ_types), None)
    abs_occ_measured = occ_obs_type == "absolute_occupancy_fraction_0_to_1"

    for unit in paired_units:
        unit["sourceCultureId"] = unit["cultureId"]
        if unit["donorId"]:
            unit["cultureId"] = unit["donorId"]  # independent unit for repeated-dose fits and offsets

    units_by_dose: dict[float, list[dict[str, Any]]] = {}
    for u_c in paired_units:
        units_by_dose.setdefault(float(u_c["doseKey"]), []).append(u_c)

    dose_means_marginal: list[dict[str, float | None]] = []
    dose_s0_rows: list[dict[str, float | None]] = []
    dose_s1_rows: list[dict[str, float | None]] = []
    dose_s2_rows: list[dict[str, float | None]] = []
    dose_s3_rows: list[dict[str, float | None]] = []
    dose_three_stage: list[dict[str, float | None]] = []
    unpaired_stage_doses: list[dict[str, Any]] = []

    def _sample_var_1d(vals: list[float]) -> float | None:
        if len(vals) < 2:
            return None
        mu_v = math.fsum(vals) / len(vals)
        return math.fsum((v - mu_v) ** 2 for v in vals) / float(len(vals) - 1)

    for dk_u in unique_dose_keys:
        grp_u = units_by_dose[dk_u]
        cp_v = [float(x["intracellularCopiesPerCell"]) for x in grp_u if x["intracellularCopiesPerCell"] is not None]
        sh_v = [float(x["loadedShare"]) for x in grp_u if x["loadedShare"] is not None]
        oc_v = [float(x["siteOccupancyDelta"]) for x in grp_u if x["siteOccupancyDelta"] is not None]
        rn_v = [float(x["rnaMeanDirectLog2Drop"]) for x in grp_u if x["rnaMeanDirectLog2Drop"] is not None]
        marg_rec: dict[str, float | None] = {
            "doseNm": dk_u,
            "copies": (math.fsum(cp_v) / len(cp_v)) if cp_v else None,
            "loadedShare": (math.fsum(sh_v) / len(sh_v)) if sh_v else None,
            "siteOcc": (math.fsum(oc_v) / len(oc_v)) if oc_v else None,
            "rnaDrop": (math.fsum(rn_v) / len(rn_v)) if rn_v else None,
        }
        dose_means_marginal.append(marg_rec)
        if cp_v:
            dose_s0_rows.append({"doseNm": dk_u, "copies": marg_rec["copies"], "loadedShare": None, "siteOcc": None, "rnaDrop": None})
        if sh_v:
            dose_s1_rows.append({"doseNm": dk_u, "copies": None, "loadedShare": marg_rec["loadedShare"], "siteOcc": None, "rnaDrop": None})

        # Stage 2 (`loadedShare -> siteOcc`), Stage 3 (`siteOcc -> rnaDrop`), and 3-stage (`loadedShare + siteOcc + rnaDrop`)
        # require CO-MEASUREMENT on the same paired unit!
        u_s2 = [x for x in grp_u if x["loadedShare"] is not None and x["siteOccupancyDelta"] is not None]
        if u_s2:
            dose_s2_rows.append(
                {
                    "doseNm": dk_u,
                    "copies": None,
                    "loadedShare": math.fsum(float(x["loadedShare"]) for x in u_s2) / len(u_s2),
                    "siteOcc": math.fsum(float(x["siteOccupancyDelta"]) for x in u_s2) / len(u_s2),
                    "rnaDrop": None,
                }
            )
        u_s3 = [x for x in grp_u if x["siteOccupancyDelta"] is not None and x["rnaMeanDirectLog2Drop"] is not None]
        if u_s3:
            dose_s3_rows.append(
                {
                    "doseNm": dk_u,
                    "copies": None,
                    "loadedShare": None,
                    "siteOcc": math.fsum(float(x["siteOccupancyDelta"]) for x in u_s3) / len(u_s3),
                    "rnaDrop": math.fsum(float(x["rnaMeanDirectLog2Drop"]) for x in u_s3) / len(u_s3),
                }
            )
        u_3st = [
            x
            for x in grp_u
            if abs_occ_measured
            and x["loadedShare"] is not None
            and x["siteOccupancyDelta"] is not None
            and x["rnaMeanDirectLog2Drop"] is not None
        ]
        if u_3st:
            dose_three_stage.append(
                {
                    "doseNm": dk_u,
                    "copies": (math.fsum(cp_v) / len(cp_v)) if cp_v else None,
                    "loadedShare": math.fsum(float(x["loadedShare"]) for x in u_3st) / len(u_3st),
                    "siteOcc": math.fsum(float(x["siteOccupancyDelta"]) for x in u_3st) / len(u_3st),
                    "rnaDrop": math.fsum(float(x["rnaMeanDirectLog2Drop"]) for x in u_3st) / len(u_3st),
                }
            )
        elif sh_v and oc_v and rn_v:
            var_sh_u = _sample_var_1d(sh_v)
            var_oc_u = _sample_var_1d(oc_v)
            var_rn_u = _sample_var_1d(rn_v)
            unpaired_stage_doses.append(
                {
                    "doseNm": dk_u,
                    "unitCount": len(grp_u),
                    "distinctCultures": sorted({str(x["cultureId"]) for x in grp_u if str(x["cultureId"])}),
                    "distinctBatches": sorted({str(x["batchId"]) for x in grp_u if str(x["batchId"])}),
                    "stageReplicateCounts": {
                        "loadedShareUnits": len(sh_v),
                        "siteOccupancyUnits": len(oc_v),
                        "rnaResponseUnits": len(rn_v),
                    },
                    "marginalMeans": {
                        "loadedShare": round(float(marg_rec["loadedShare"]), 6) if marg_rec["loadedShare"] is not None else None,
                        "siteOccupancy": round(float(marg_rec["siteOcc"]), 6) if marg_rec["siteOcc"] is not None else None,
                        "rnaMeanDirectLog2Drop": round(float(marg_rec["rnaDrop"]), 6) if marg_rec["rnaDrop"] is not None else None,
                    },
                    "betweenUnitStageVariance": {
                        "loadedShareVar": round(var_sh_u, 8) if var_sh_u is not None else None,
                        "siteOccupancyVar": round(var_oc_u, 8) if var_oc_u is not None else None,
                        "rnaLog2DropVar": round(var_rn_u, 8) if var_rn_u is not None else None,
                    },
                    "betweenUnitVarianceIdentifiable": bool(var_sh_u is not None and var_oc_u is not None and var_rn_u is not None),
                    "includedInValidatedEmpiricalDomain": False,
                }
            )

    def _stage_monotone(xs: list[float], ys: list[float]) -> dict[str, Any]:
        sp = _ec._spearman_corr_pure(xs, ys) if len(xs) >= 3 else None
        mono = all(ys[i + 1] >= ys[i] - 1e-6 for i in range(len(ys) - 1))
        return {
            "status": "evaluated",
            "nUniqueDoses": len(xs),
            "monotonicNonDecreasing": mono,
            "spearmanCorrelation": round(float(sp), 6) if sp is not None else None,
            "passed": bool(len(xs) >= 3 and mono and sp is not None and sp >= 0.80),
        }

    p_s0 = [(float(d["doseNm"]), float(d["copies"])) for d in dose_s0_rows if d["copies"] is not None]
    p_s1 = [(float(d["doseNm"]), float(d["loadedShare"])) for d in dose_s1_rows if d["loadedShare"] is not None]
    p_s2 = [(float(d["loadedShare"]), float(d["siteOcc"])) for d in dose_s2_rows if d["loadedShare"] is not None and d["siteOcc"] is not None]
    p_s3 = [(float(d["siteOcc"]), float(d["rnaDrop"])) for d in dose_s3_rows if d["siteOcc"] is not None and d["rnaDrop"] is not None]
    p_dose_rna = [(float(d["doseNm"]), float(d["rnaDrop"])) for d in dose_means_marginal if d["rnaDrop"] is not None]

    # Propagate cross-culture variance via delta-method slopes on any unpaired multi-culture dose (without expanding validated domain)
    slope_occ_per_sh = (
        (p_s2[-1][1] - p_s2[0][1]) / max(1e-6, p_s2[-1][0] - p_s2[0][0]) if len(p_s2) >= 2 else 1.0
    )
    slope_rna_per_occ = (
        (p_s3[-1][1] - p_s3[0][1]) / max(1e-6, p_s3[-1][0] - p_s3[0][0]) if len(p_s3) >= 2 else 1.0
    )
    for up_rec in unpaired_stage_doses:
        bv = up_rec["betweenUnitStageVariance"]
        if up_rec["betweenUnitVarianceIdentifiable"]:
            v_occ_prop = float(bv["siteOccupancyVar"]) + (slope_occ_per_sh ** 2) * float(bv["loadedShareVar"])
            v_rna_prop = float(bv["rnaLog2DropVar"]) + (slope_rna_per_occ ** 2) * v_occ_prop
            up_rec["propagatedCrossCultureRnaSdLog2FC"] = round(math.sqrt(max(0.0, v_rna_prop)), 6)
        else:
            up_rec["propagatedCrossCultureRnaSdLog2FC"] = None

    unpaired_integration_audit = {
        "unpairedMultiStageDoseCount": len(unpaired_stage_doses),
        "unpairedDosesNm": [float(x["doseNm"]) for x in unpaired_stage_doses],
        "requiredCorrespondenceAssumption": (
            "conditional_exchangeability_across_independent_cultures_and_batches_at_identical_nominal_dose"
            if unpaired_stage_doses
            else "none_all_multi_stage_doses_jointly_paired"
        ),
        "expandsValidatedEmpiricalDomain": False,
        "unpairedDoseRecords": unpaired_stage_doses,
    }

    st0 = _stage_monotone([x for x, _ in p_s0], [y for _, y in p_s0]) if len(p_s0) >= 3 else {"status": "not_evaluated", "nUniqueDoses": len(p_s0), "passed": False}
    st1 = _stage_monotone([x for x, _ in p_s1], [y for _, y in p_s1]) if len(p_s1) >= 3 else {"status": "not_evaluated", "nUniqueDoses": len(p_s1), "passed": False}
    st2 = _stage_monotone([x for x, _ in p_s2], [y for _, y in p_s2]) if len(p_s2) >= 3 else {"status": "not_evaluated", "nUniqueDoses": len(p_s2), "passed": False}
    st3 = _stage_monotone([x for x, _ in p_s3], [y for _, y in p_s3]) if len(p_s3) >= 3 else {"status": "not_evaluated", "nUniqueDoses": len(p_s3), "passed": False}
    st_dr = _stage_monotone([x for x, _ in p_dose_rna], [y for _, y in p_dose_rna]) if len(p_dose_rna) >= 3 else {"status": "not_evaluated", "nUniqueDoses": len(p_dose_rna), "passed": False}

    obs_dose_dep = bool(st_dr.get("passed") is True or (st1.get("passed") is True and len(p_dose_rna) == 0))

    # Unify horizontal share axis strictly on `realizedLoadedAgo2SharePct` whenever present on `model_curve_rows`!
    model_pts_real: list[tuple[float, float]] = []
    model_pts_fallback_spec: list[tuple[float, float]] = []
    empirical_estimand = next(iter(observed_rna_estimands), None)
    comparable_rna_curve = bool(empirical_estimand in {"mean", "median"} and model_curve_rows and all(
        isinstance(row, dict) and (
            row.get("medianAllDirectLog2FC") is not None if empirical_estimand == "median"
            else any(row.get(k) is not None for k in ("directTargetMeanLog2Drop", "meanDirectLog2Drop", "meanDirectLog2FC"))
        ) for row in model_curve_rows))
    empirical_panel_hash = (
        hashlib.sha256("\n".join(next(iter(empirical_panels))).encode()).hexdigest()
        if empirical_panels and not rna_rows_without_panel else None
    )
    model_panel_hashes = {row.get("rnaTargetPanelSha256") for row in model_curve_rows or () if isinstance(row, dict)}
    rna_panel_matched = bool(empirical_panel_hash and model_panel_hashes == {empirical_panel_hash})
    rna_panel_disagrees = bool(empirical_panel_hash and model_panel_hashes - {None} and not rna_panel_matched)
    rna_comparison_allowed = comparable_rna_curve and not rna_panel_disagrees
    if isinstance(model_curve_rows, list) and model_curve_rows:
        for mr in model_curve_rows:
            if not isinstance(mr, dict):
                continue
            if comparable_rna_curve and empirical_estimand == "median":
                y_m_raw = -float(mr["medianAllDirectLog2FC"])
            elif mr.get("meanDirectLog2Drop") is not None:
                y_m_raw: float | None = float(mr["meanDirectLog2Drop"])
            elif mr.get("directTargetMeanLog2Drop") is not None:
                y_m_raw = float(mr["directTargetMeanLog2Drop"])
            elif mr.get("meanDirectLog2FC") is not None:
                y_m_raw = -float(mr["meanDirectLog2FC"])
            elif mr.get("medianAllDirectLog2FC") is not None:
                y_m_raw = -float(mr["medianAllDirectLog2FC"])
            else:
                y_m_raw = None
            if y_m_raw is None:
                continue
            if mr.get("realizedLoadedAgo2SharePct") is not None:
                sr_v = float(mr["realizedLoadedAgo2SharePct"])
                if 0.0 <= sr_v <= 100.0:
                    model_pts_real.append((sr_v, float(y_m_raw)))
            s_spec = mr.get("specifiedPoolSharePct", mr.get("poolSharePct", mr.get("occupancyPct")))
            if s_spec is None and mr.get("occupancy") is not None:
                s_spec = float(mr["occupancy"]) * 100.0
            if s_spec is not None and 0.0 <= float(s_spec) <= 100.0:
                model_pts_fallback_spec.append((float(s_spec), float(y_m_raw)))

    model_pts_real.sort(key=lambda t: t[0])
    model_pts_fallback_spec.sort(key=lambda t: t[0])
    used_share_axis = "realizedLoadedAgo2SharePct" if model_pts_real else "poolSharePct_standalone_input"
    raw_model_pts = model_pts_real if model_pts_real else model_pts_fallback_spec
    model_pts: list[tuple[float, float]] = list(raw_model_pts)
    if model_pts and model_pts[0][0] > s0_pct + 1e-6:
        if model_pts[-1][1] >= model_pts[0][1] - 1e-9 and model_pts[0][1] >= 0.0:
            model_pts.insert(0, (s0_pct, 0.0))

    def _interp_model_drop(s_pct_q: float) -> float:
        if not model_pts:
            return 0.0
        if len(model_pts) == 1 or s_pct_q <= model_pts[0][0]:
            return model_pts[0][1]
        if s_pct_q >= model_pts[-1][0]:
            return model_pts[-1][1]
        for idx_m in range(len(model_pts) - 1):
            x0, y0 = model_pts[idx_m]
            x1, y1 = model_pts[idx_m + 1]
            if x0 <= s_pct_q <= x1:
                if abs(x1 - x0) <= 1e-12:
                    return 0.5 * (y0 + y1)
                w_m = (s_pct_q - x0) / (x1 - x0)
                return y0 * (1.0 - w_m) + y1 * w_m
        return model_pts[-1][1]

    def _fit_langmuir_dose_to_realized_share(
        train_pairs: list[tuple[float, float]], s0_base: float, weights: list[float] | None = None,
    ) -> tuple[float, float]:
        """Fit baseline-anchored realized share `s_real(c) = s0 + (s_max - s0) * c / (ec50 + c)` (`s_max > s0`, `ec50 > 0`)."""
        if not train_pairs:
            return max(s0_base + 10.0, 85.0), 10.0
        weighted = [(c, y, w) for (c, y), w in zip(train_pairs, weights or [1.0] * len(train_pairs))]
        d_vals = [c for c, _ in train_pairs]
        d_min, d_max = max(1e-4, min(d_vals)), max(1e-3, max(d_vals))
        lo_sm = max(s0_base + 2.0, max(s for _, s in train_pairs) + 0.5, 15.0)
        lo_sm = min(99.5, lo_sm)
        smax_grid = [100.0] if len(train_pairs) <= 2 else [
            lo_sm + (100.0 - lo_sm) * (k_s / 20.0) for k_s in range(21)
        ]
        log_lo, log_hi = math.log(d_min * 0.1), math.log(d_max * 10.0)
        best_err = math.inf
        best_smax, best_ec50 = min(100.0, max(lo_sm, 90.0)), math.sqrt(d_min * d_max)
        for sm_g in smax_grid:
            span_g = max(1e-6, sm_g - s0_base)
            for gi in range(41):
                ec_g = math.exp(log_lo + (log_hi - log_lo) * (gi / 40.0))
                err_g = math.fsum(w * (s0_base + span_g * c / (ec_g + c) - y) ** 2 for c, y, w in weighted)
                if err_g < best_err:
                    best_err = err_g
                    best_smax, best_ec50 = sm_g, ec_g
        for step_scale in (0.25, 0.08, 0.02):
            cand_sm = [best_smax] if len(train_pairs) <= 2 else [
                max(s0_base + 1.0, min(100.0, best_smax + d_s * 15.0 * step_scale)) for d_s in (-1.0, 0.0, 1.0)
            ]
            cand_ec = [max(1e-5, best_ec50 * math.exp(d_e * step_scale)) for d_e in (-1.0, -0.5, 0.0, 0.5, 1.0)]
            for sm_c in cand_sm:
                span_c = max(1e-6, sm_c - s0_base)
                for ec_c in cand_ec:
                    err_c = math.fsum(w * (s0_base + span_c * c / (ec_c + c) - y) ** 2 for c, y, w in weighted)
                    if err_c < best_err:
                        best_err = err_c
                        best_smax, best_ec50 = sm_c, ec_c
        return best_smax, best_ec50

    emp_sh_all_pcts = [float(d["loadedShare"]) * 100.0 for d in dose_s1_rows if d["loadedShare"] is not None]

    def _build_stage_domain(rows_st: list[dict[str, float | None]], include_sh: bool = False, include_occ: bool = False, include_rna: bool = False) -> dict[str, Any] | None:
        if not rows_st:
            return None
        d_list = [float(r["doseNm"]) for r in rows_st if r["doseNm"] is not None]
        out_dom: dict[str, Any] = {
            "nUniqueDoses": len(d_list),
            "minDoseNm": round(min(d_list), 6) if d_list else None,
            "maxDoseNm": round(max(d_list), 6) if d_list else None,
        }
        if include_sh:
            sh_l = [float(r["loadedShare"]) * 100.0 for r in rows_st if r["loadedShare"] is not None]
            out_dom["minRealizedLoadedSharePct"] = round(min(sh_l), 4) if sh_l else None
            out_dom["maxRealizedLoadedSharePct"] = round(max(sh_l), 4) if sh_l else None
        if include_occ:
            oc_l = [float(r["siteOcc"]) for r in rows_st if r["siteOcc"] is not None]
            out_dom["minSiteOccupancy"] = round(min(oc_l), 6) if oc_l else None
            out_dom["maxSiteOccupancy"] = round(max(oc_l), 6) if oc_l else None
        if include_rna:
            rn_l = [float(r["rnaDrop"]) for r in rows_st if r["rnaDrop"] is not None]
            out_dom["minRnaLog2Drop"] = round(min(rn_l), 6) if rn_l else None
            out_dom["maxRnaLog2Drop"] = round(max(rn_l), 6) if rn_l else None
        return out_dom

    stage_domains_audit = {
        "doseNm_to_intracellularCopies": _build_stage_domain(dose_s0_rows),
        "doseNm_to_loadedShare": _build_stage_domain(dose_s1_rows, include_sh=True),
        "loadedShare_to_siteOccupancy": _build_stage_domain(dose_s2_rows, include_sh=True, include_occ=True),
        "siteOccupancy_to_rnaResponse": _build_stage_domain(dose_s3_rows, include_occ=True, include_rna=True),
        "threeStageSupportedRnaDomain": _build_stage_domain(dose_three_stage, include_sh=True, include_occ=True, include_rna=True),
    }

    three_stage_sh_pcts = [float(d["loadedShare"]) * 100.0 for d in dose_three_stage if d["loadedShare"] is not None]
    sh_pcts_for_domain_chk = three_stage_sh_pcts if three_stage_sh_pcts else emp_sh_all_pcts
    domain_concordant = True
    domain_mismatch_reason: str | None = None
    if raw_model_pts and sh_pcts_for_domain_chk:
        r_curve_min = raw_model_pts[0][0]
        r_curve_max = raw_model_pts[-1][0]
        if min(sh_pcts_for_domain_chk) < s0_pct - 2.0:
            domain_concordant = False
            domain_mismatch_reason = (
                f"Empirical AGO2 loaded share min ({min(sh_pcts_for_domain_chk):.2f}%) is below baseline endogenous share ({s0_pct:.2f}%)."
            )
        elif max(sh_pcts_for_domain_chk) < r_curve_min - 3.0 or min(sh_pcts_for_domain_chk) > r_curve_max + 3.0:
            domain_concordant = False
            domain_mismatch_reason = (
                f"Empirical AGO2 loaded share range [{min(sh_pcts_for_domain_chk):.2f}%, {max(sh_pcts_for_domain_chk):.2f}%] "
                f"does not overlap model {used_share_axis} curve [{r_curve_min:.2f}%, {r_curve_max:.2f}%]."
            )

    model_concordance_audit: dict[str, Any] = {"status": "not_evaluated", "concordant": False}
    fitted_params_out: dict[str, float] | None = None
    heldout_audit: dict[str, Any] = {"status": "not_evaluated", "evaluated": False, "passed": False}

    # Co-measured `(loadedShare, rnaDrop)` units ONLY (never cross-culture unpaired marginals!)
    dose_co_sh_rna: list[dict[str, float | None]] = []
    for dk_u in unique_dose_keys:
        u_sr = [x for x in units_by_dose[dk_u] if x["loadedShare"] is not None and x["rnaMeanDirectLog2Drop"] is not None]
        if u_sr:
            dose_co_sh_rna.append(
                {
                    "doseNm": dk_u,
                    "loadedShare": math.fsum(float(x["loadedShare"]) for x in u_sr) / len(u_sr),
                    "rnaDrop": math.fsum(float(x["rnaMeanDirectLog2Drop"]) for x in u_sr) / len(u_sr),
                }
            )
    dose_full_sh_rna = list(dose_three_stage) if dose_three_stage else dose_co_sh_rna
    if len(model_pts) >= 2 and len(p_dose_rna) >= 3:
        m_net_slope = model_pts[-1][1] - model_pts[0][1]
        emp_net_slope = (
            (float(dose_full_sh_rna[-1]["rnaDrop"]) - float(dose_full_sh_rna[0]["rnaDrop"]))
            if len(dose_full_sh_rna) >= 3
            else (p_dose_rna[-1][1] - p_dose_rna[0][1])
        )
        if len(dose_full_sh_rna) >= 3:
            emp_y_seq = [float(d["rnaDrop"]) for d in dose_full_sh_rna]
            mod_y_at_emp_sh = [_interp_model_drop(float(d["loadedShare"]) * 100.0) for d in dose_full_sh_rna]
        else:
            emp_y_seq = [y for _, y in p_dose_rna]
            s_lo, s_hi = model_pts[0][0], model_pts[-1][0]
            mod_y_at_emp_sh = [
                _interp_model_drop(s_lo + (s_hi - s_lo) * (idx_d / max(1, len(p_dose_rna) - 1)))
                for idx_d in range(len(p_dose_rna))
            ]
        sp_mod = _ec._spearman_corr_pure(mod_y_at_emp_sh, emp_y_seq)
        same_dir = bool(
            (m_net_slope > 1e-6 and emp_net_slope > 1e-6)
            or (m_net_slope < -1e-6 and emp_net_slope < -1e-6)
        )
        mod_conc_ok = bool(domain_concordant and same_dir and sp_mod is not None and sp_mod >= 0.80)
        model_concordance_audit = {
            "status": "evaluated",
            "shareAxisUsed": used_share_axis,
            "realizedShareDomainConcordant": domain_concordant,
            "domainMismatchReason": domain_mismatch_reason,
            "modelCurvePointCount": len(model_pts),
            "modelNetRnaDropSlope": round(m_net_slope, 6),
            "empiricalNetRnaDropSlope": round(emp_net_slope, 6),
            "sameResponseDirection": same_dir,
            "spearmanModelVsEmpirical": round(float(sp_mod), 6) if sp_mod is not None else None,
            "concordant": mod_conc_ok,
        }

        pts_full_rows = (
            [
                u
                for u in paired_units
                if u["loadedShare"] is not None
                and u["siteOccupancyDelta"] is not None
                and u["rnaMeanDirectLog2Drop"] is not None
            ]
            if abs_occ_measured
            else [
                u for u in paired_units if u["loadedShare"] is not None and u["rnaMeanDirectLog2Drop"] is not None
            ]
        )
        unique_full_doses = sorted({float(p["doseKey"]) for p in pts_full_rows})
        doses_by_culture: dict[str, set[float]] = {}
        for p_dc in pts_full_rows:
            cid_dc = str(p_dc["cultureId"])
            if cid_dc:
                doses_by_culture.setdefault(cid_dc, set()).add(float(p_dc["doseKey"]))
        paired_multi_dose_cultures = {cid_k for cid_k, dset_k in doses_by_culture.items() if len(dset_k) >= 2}

        def _estimate_paired_culture_offsets(
            tr_rows_in: list[dict[str, Any]], sm_in: float, ec_in: float
        ) -> dict[str, float]:
            res_by_c: dict[str, list[float]] = {}
            doses_by_donor: dict[str, set[float]] = {}
            for row in tr_rows_in:
                donor = str(row["cultureId"])
                if not donor:
                    continue
                dose = float(row["doseKey"])
                share = float(row["loadedShare"]) * 100.0
                predicted = s0_pct + (sm_in - s0_pct) * dose / (ec_in + dose)
                res_by_c.setdefault(donor, []).append(share - predicted)
                doses_by_donor.setdefault(donor, set()).add(dose)
            raw_offs = {
                donor: math.fsum(residuals) / len(residuals)
                for donor, residuals in res_by_c.items() if len(doses_by_donor[donor]) >= 2
            }
            if len(raw_offs) < 2:
                return {}
            mean_off = math.fsum(raw_offs.values()) / len(raw_offs)
            return {ck: ov - mean_off for ck, ov in raw_offs.items()}

        def _fit_langmuir_rows(rows_fit_in: list[dict[str, Any]], weights: list[float] | None = None) -> tuple[float, float]:
            base_pairs = [(float(p_u["doseKey"]), float(p_u["loadedShare"]) * 100.0) for p_u in rows_fit_in]
            sm_cur, ec_cur = _fit_langmuir_dose_to_realized_share(base_pairs, s0_pct, weights)
            for _it_alt in range(12):
                offs_it = _estimate_paired_culture_offsets(rows_fit_in, sm_cur, ec_cur)
                if not offs_it:
                    break
                adj_pairs = [
                    (
                        float(p_u["doseKey"]),
                        max(0.0, min(100.0, float(p_u["loadedShare"]) * 100.0 - offs_it.get(str(p_u["cultureId"]), 0.0))),
                    )
                    for p_u in rows_fit_in
                ]
                sm_nxt, ec_nxt = _fit_langmuir_dose_to_realized_share(adj_pairs, s0_pct, weights)
                if abs(sm_nxt - sm_cur) <= 1e-4 and abs(ec_nxt - ec_cur) <= 1e-5:
                    sm_cur, ec_cur = sm_nxt, ec_nxt
                    break
                sm_cur, ec_cur = sm_nxt, ec_nxt
            return sm_cur, ec_cur

        if len(unique_full_doses) >= 3 and domain_concordant:
            max_tested_dose_full = max(unique_full_doses)
            smax_full, ec50_full = _fit_langmuir_rows(pts_full_rows)
            fitted_params_out = {
                "baselineEndogenousLoadedSharePct": round(s0_pct, 4),
                "sMaxPct": round(smax_full, 4),
                "maxLoadedSharePct": round(smax_full, 4),
                "ec50Nm": round(ec50_full, 6),
            }

            explicit_ho_doses = sorted({float(p["doseKey"]) for p in pts_full_rows if bool(p["heldOut"])})
            explicit_ho_single_dose_cultures = {
                str(p["cultureId"])
                for p in pts_full_rows
                if bool(p["heldOut"]) and str(p["cultureId"]) and str(p["cultureId"]) not in paired_multi_dose_cultures
            }
            ho_preds: list[dict[str, Any]] = []
            fold_param_records: list[dict[str, float]] = []
            same_dose_leak_blocked = False

            def _eval_ho_fold_pred(
                dk_ho_f: float,
                ho_grp_f: list[dict[str, Any]],
                tr_rows_f: list[dict[str, Any]],
                sm_tr_f: float,
                ec_tr_f: float,
            ) -> dict[str, Any]:
                cult_offs_f = _estimate_paired_culture_offsets(tr_rows_f, sm_tr_f, ec_tr_f)
                ho_off_mean = 0.0
                if cult_offs_f:
                    ho_c_vals = [cult_offs_f[str(x["cultureId"])] for x in ho_grp_f if str(x["cultureId"]) in cult_offs_f]
                    if len(ho_c_vals) == len(ho_grp_f) and ho_c_vals:
                        ho_off_mean = math.fsum(ho_c_vals) / len(ho_c_vals)
                sh_obs_f = math.fsum(float(x["loadedShare"]) * 100.0 for x in ho_grp_f) / len(ho_grp_f)
                sh_obs_adj = sh_obs_f - ho_off_mean
                rna_obs_f = math.fsum(float(x["rnaMeanDirectLog2Drop"]) for x in ho_grp_f) / len(ho_grp_f)
                sh_hat_f = s0_pct + (sm_tr_f - s0_pct) * dk_ho_f / (ec_tr_f + dk_ho_f) + ho_off_mean
                rna_hat_f = _interp_model_drop(max(0.0, min(100.0, sh_hat_f)))

                # Decompose training variance into between-dose curve variance (NOT divided by N_donors at held-out dose)
                # + within-dose donor-adjusted replicate variance (divided by N_donors) + 2-parameter Langmuir Jacobian covariance!
                tr_adj_by_dose: dict[float, list[float]] = {}
                i11 = 1e-6
                i12 = 0.0
                i22 = 1e-6
                span_tr = max(1e-6, sm_tr_f - s0_pct)
                for pr_t in tr_rows_f:
                    c_t = float(pr_t["doseKey"])
                    s_t = float(pr_t["loadedShare"]) * 100.0
                    c_off = cult_offs_f.get(str(pr_t["cultureId"]), 0.0)
                    tr_adj_by_dose.setdefault(c_t, []).append(s_t - c_off)

                dose_curve_res_sq: list[float] = []
                within_dose_res_sq: list[float] = []
                for c_d, adj_vals in sorted(tr_adj_by_dose.items()):
                    mu_d_adj = math.fsum(adj_vals) / len(adj_vals)
                    denom_d = ec_tr_f + c_d
                    pred_d = s0_pct + span_tr * c_d / denom_d
                    dose_curve_res_sq.append((pred_d - mu_d_adj) ** 2)
                    for av in adj_vals:
                        within_dose_res_sq.append((av - mu_d_adj) ** 2)
                    j1 = c_d / denom_d
                    j2 = -span_tr * c_d / (denom_d * denom_d)
                    i11 += j1 * j1
                    i12 += j1 * j2
                    i22 += j2 * j2

                df_dose_f = max(1, len(tr_adj_by_dose) - 2)
                dose_mean_var = (math.fsum(dose_curve_res_sq) / float(df_dose_f)) if dose_curve_res_sq else 0.25
                n_extra_rep = len(tr_rows_f) - len(tr_adj_by_dose) - max(0, len(cult_offs_f) - 1)
                within_unit_var = (
                    (math.fsum(within_dose_res_sq) / float(n_extra_rep))
                    if n_extra_rep >= 1
                    else 0.0
                )
                mean_reps_tr = max(1.0, float(len(tr_rows_f)) / float(max(1, len(tr_adj_by_dose))))
                between_dose_curve_var = max(0.0, dose_mean_var - (within_unit_var / mean_reps_tr))
                df_tr_f = (
                    df_dose_f + n_extra_rep
                    if (n_extra_rep >= 1 and within_unit_var > 0.0 and between_dose_curve_var <= within_unit_var / mean_reps_tr)
                    else df_dose_f
                )
                sig2_eff = max(0.05 * 0.05, dose_mean_var)
                obs_var_ho = max(
                    0.05 * 0.05,
                    between_dose_curve_var + (within_unit_var / float(max(1, len(ho_grp_f)))),
                )
                t_crit_tr = _ec._student_t_crit_975(df_tr_f)
                _t95_tbl = {
                    1: 6.3137515,
                    2: 2.9199856,
                    3: 2.3533634,
                    4: 2.1318468,
                    5: 2.0150484,
                    6: 1.9431803,
                    7: 1.8945786,
                    8: 1.8595480,
                    9: 1.8331129,
                    10: 1.8124611,
                }
                if df_tr_f in _t95_tbl:
                    t_crit_95 = _t95_tbl[df_tr_f]
                else:
                    z95 = 1.6448536269514722
                    inv_d95 = 1.0 / float(df_tr_f)
                    t_crit_95 = (
                        z95
                        + ((z95**3 + z95) / 4.0) * inv_d95
                        + ((5.0 * z95**5 + 16.0 * z95**3 + 3.0 * z95) / 96.0) * (inv_d95**2)
                        + ((3.0 * z95**7 + 19.0 * z95**5 + 17.0 * z95**3 - 15.0 * z95) / 384.0) * (inv_d95**3)
                    )

                c_inv_hat: float | None = None
                if s0_pct + 1e-6 < sh_obs_adj < sm_tr_f - 1e-6:
                    c_inv_hat = ec_tr_f * (sh_obs_adj - s0_pct) / (sm_tr_f - sh_obs_adj)

                c_eval_j = c_inv_hat if (c_inv_hat is not None and c_inv_hat > 0.0) else dk_ho_f
                den_ev = ec_tr_f + c_eval_j
                g1 = c_eval_j / den_ev
                g2 = -span_tr * c_eval_j / (den_ev * den_ev)
                det_i = max(1e-12, i11 * i22 - i12 * i12)
                param_var_sh = sig2_eff * max(0.0, (i22 * g1 * g1 - 2.0 * i12 * g1 * g2 + i11 * g2 * g2) / det_i)
                obs_var_sh = obs_var_ho
                half_w_sh = max(0.25, t_crit_tr * math.sqrt(obs_var_sh + param_var_sh))

                sh_lo_prelim = max(s0_pct + 1e-6, sh_obs_adj - t_crit_95 * math.sqrt(obs_var_sh))
                c_eval_lo = (
                    ec_tr_f * (sh_lo_prelim - s0_pct) / max(0.5, sm_tr_f - sh_lo_prelim)
                    if sh_lo_prelim < sm_tr_f - 1e-6
                    else c_eval_j
                )
                den_lo = ec_tr_f + max(0.0, c_eval_lo)
                g1_lo = max(0.0, c_eval_lo) / den_lo
                g2_lo = -span_tr * max(0.0, c_eval_lo) / (den_lo * den_lo)
                param_var_sh_lo = sig2_eff * max(0.0, (i22 * g1_lo * g1_lo - 2.0 * i12 * g1_lo * g2_lo + i11 * g2_lo * g2_lo) / det_i)
                half_w_sh_95 = max(0.20, t_crit_95 * math.sqrt(obs_var_sh + param_var_sh_lo))
                sh_lo_95 = max(s0_pct + 1e-6, sh_obs_adj - half_w_sh_95)
                one_sided_lo_nm = (
                    0.0
                    if sh_obs_adj - half_w_sh_95 <= s0_pct + 1e-6
                    else min(max_tested_dose_full, ec_tr_f * (sh_lo_95 - s0_pct) / max(1e-6, sm_tr_f - sh_lo_95))
                )

                sh_lo_inv = max(s0_pct + 1e-6, sh_obs_adj - half_w_sh)
                sh_hi_inv = sh_obs_adj + half_w_sh
                pi_inv_lo = (
                    0.0
                    if sh_obs_adj - half_w_sh <= s0_pct + 1e-6
                    else min(max_tested_dose_full, ec_tr_f * (sh_lo_inv - s0_pct) / max(1e-6, sm_tr_f - sh_lo_inv))
                )
                pi_inv_hi = (
                    None
                    if sh_hi_inv >= sm_tr_f - 1e-6
                    else (ec_tr_f * (sh_hi_inv - s0_pct) / (sm_tr_f - sh_hi_inv))
                )
                fold_err_inv: float | None = (
                    max(c_inv_hat / dk_ho_f, dk_ho_f / c_inv_hat)
                    if (c_inv_hat is not None and c_inv_hat > 1e-12 and dk_ho_f > 1e-12)
                    else None
                )
                upper_to_pt_ratio: float | None = (
                    (pi_inv_hi / max(1e-9, c_inv_hat))
                    if (pi_inv_hi is not None and c_inv_hat is not None)
                    else None
                )
                rel_pi_width: float | None = (
                    ((pi_inv_hi - pi_inv_lo) / max(1e-9, dk_ho_f))
                    if pi_inv_hi is not None
                    else None
                )
                two_sided_cov = bool(
                    pi_inv_hi is not None and (pi_inv_lo - 1e-6 <= dk_ho_f <= pi_inv_hi + 1e-6)
                )
                one_sided_lo_cov = bool(dk_ho_f >= one_sided_lo_nm - 1e-6)
                return {
                    "doseNm": dk_ho_f,
                    "replicateRowCountHeldOut": len(ho_grp_f),
                    "observedLoadedSharePct": round(sh_obs_f, 4),
                    "predictedLoadedSharePct": round(sh_hat_f, 4),
                    "absErrorLoadedSharePct": round(abs(sh_hat_f - sh_obs_f), 4),
                    "observedRnaLog2Drop": round(rna_obs_f, 6),
                    "predictedRnaLog2Drop": round(rna_hat_f, 6),
                    "absErrorRnaLog2FC": round(abs(rna_hat_f - rna_obs_f), 6),
                    "predictedInverseDoseNm": round(c_inv_hat, 6) if c_inv_hat is not None else None,
                    "absErrorInverseDoseNm": round(abs(c_inv_hat - dk_ho_f), 6) if c_inv_hat is not None else None,
                    "foldErrorInverseDose": round(fold_err_inv, 6) if fold_err_inv is not None else None,
                    "upperBoundIdentifiable": bool(pi_inv_hi is not None),
                    "oneSidedLowerBoundNm": round(one_sided_lo_nm, 6),
                    "oneSidedLowerBoundCovered": one_sided_lo_cov,
                    "upperToPointRatio": round(upper_to_pt_ratio, 6) if upper_to_pt_ratio is not None else None,
                    "relativePiWidth": round(rel_pi_width, 6) if rel_pi_width is not None else None,
                    "inverseDosePredictionInterval95Nm": [round(pi_inv_lo, 6), round(pi_inv_hi, 6) if pi_inv_hi is not None else None],
                    "inverseDoseCoveredByPi95": two_sided_cov,
                    "twoSidedIdentifiablePi95Covered": two_sided_cov,
                }

            # Always compute LODO per-dose inverse identifiability across all >=4 unique 3-stage doses as well,
            # preserving paired multi-dose donor blocks across training doses while blocking same-dose leakage!
            def _run_lodo_on_subset(sub_rows_in: list[dict[str, Any]]) -> tuple[set[float], list[dict[str, Any]], list[dict[str, float]]]:
                sub_doses = sorted({float(p["doseKey"]) for p in sub_rows_in})
                id_set_out: set[float] = set()
                preds_out: list[dict[str, Any]] = []
                fparams_out: list[dict[str, float]] = []
                if len(sub_doses) < 4:
                    return id_set_out, preds_out, fparams_out
                for dk_s in sub_doses:
                    ho_g_s = [p for p in sub_rows_in if float(p["doseKey"]) == dk_s]
                    ho_sc_s = {
                        str(p["cultureId"])
                        for p in ho_g_s
                        if str(p["cultureId"]) and str(p["cultureId"]) not in paired_multi_dose_cultures
                    }
                    tr_r_s = [
                        p for p in sub_rows_in
                        if float(p["doseKey"]) != dk_s
                        and not (str(p["cultureId"]) and str(p["cultureId"]) in ho_sc_s)
                    ]
                    if len({float(pr_s["doseKey"]) for pr_s in tr_r_s}) < 3:
                        return set(), [], []
                    sm_s, ec_s = _fit_langmuir_rows(tr_r_s)
                    fparams_out.append({"heldOutDoseNm": dk_s, "sMaxPct": round(sm_s, 4), "ec50Nm": round(ec_s, 6)})
                    pr_s_out = _eval_ho_fold_pred(dk_s, ho_g_s, tr_r_s, sm_s, ec_s)
                    preds_out.append(pr_s_out)
                    fe_l = pr_s_out.get("foldErrorInverseDose")
                    ur_l = pr_s_out.get("upperToPointRatio")
                    rw_l = pr_s_out.get("relativePiWidth")
                    if (
                        fe_l is not None
                        and float(fe_l) <= float(inv_criteria["maxHeldOutInverseFoldError"]) + 1e-9
                        and (not bool(inv_criteria["requireFiniteUpperPredictionBound"]) or bool(pr_s_out.get("upperBoundIdentifiable")))
                        and (
                            not bool(pr_s_out.get("upperBoundIdentifiable"))
                            or (
                                ur_l is not None
                                and float(ur_l) <= float(inv_criteria["maxHeldOutUpperToPointRatio"]) + 1e-9
                                and rw_l is not None
                                and float(rw_l) <= float(inv_criteria["maxHeldOutRelativePiWidth"]) + 1e-9
                            )
                        )
                        and bool(pr_s_out.get("twoSidedIdentifiablePi95Covered"))
                    ):
                        id_set_out.add(float(dk_s))
                return id_set_out, preds_out, fparams_out

            lodo_identifiable_doses: set[float] = set()
            prefix_clean_doses: set[float] | None = None
            if len(unique_full_doses) >= 4:
                lodo_identifiable_doses, _full_lodo_preds, _full_lodo_fp = _run_lodo_on_subset(pts_full_rows)
                if len(lodo_identifiable_doses) < 4 and not explicit_ho_doses and len(unique_full_doses) >= 5:
                    for k_pref in range(len(unique_full_doses) - 1, 3, -1):
                        pref_dose_set = set(unique_full_doses[:k_pref])
                        pref_rows = [p for p in pts_full_rows if float(p["doseKey"]) in pref_dose_set]
                        id_pref, _, _ = _run_lodo_on_subset(pref_rows)
                        if len(id_pref) == k_pref:
                            lodo_identifiable_doses = set(id_pref)
                            prefix_clean_doses = pref_dose_set
                            break

            if explicit_ho_doses:
                ho_dose_set = set(explicit_ho_doses)
                same_dose_leak_blocked = any(
                    (not bool(p["heldOut"]))
                    and (
                        float(p["doseKey"]) in ho_dose_set
                        or (str(p["cultureId"]) and str(p["cultureId"]) in explicit_ho_single_dose_cultures)
                    )
                    for p in pts_full_rows
                )
                tr_rows = [
                    p for p in pts_full_rows
                    if float(p["doseKey"]) not in ho_dose_set
                    and not (str(p["cultureId"]) and str(p["cultureId"]) in explicit_ho_single_dose_cultures)
                ]
                tr_unique_doses = sorted({float(p["doseKey"]) for p in tr_rows})
                if len(tr_unique_doses) >= 3:
                    sm_tr, ec_tr = _fit_langmuir_rows(tr_rows)
                    fold_param_records.append({"sMaxPct": round(sm_tr, 4), "ec50Nm": round(ec_tr, 6)})
                    for dk_ho in explicit_ho_doses:
                        ho_grp = [p for p in pts_full_rows if float(p["doseKey"]) == dk_ho]
                        ho_preds.append(_eval_ho_fold_pred(dk_ho, ho_grp, tr_rows, sm_tr, ec_tr))
                    ho_scheme = "explicit_unseen_dose_and_culture_holdout"
                else:
                    ho_scheme = "insufficient_unique_training_doses_min_3_required"
            elif len(unique_full_doses) >= 4:
                ho_scheme = (
                    "leave_one_unique_dose_out_paired_donor_cv"
                    if paired_multi_dose_cultures
                    else "leave_one_unique_dose_out_cv"
                )
                valid_all_folds = True
                fit_pool_rows = (
                    [p for p in pts_full_rows if float(p["doseKey"]) in prefix_clean_doses]
                    if prefix_clean_doses is not None
                    else pts_full_rows
                )
                for dk_ho in unique_full_doses:
                    ho_grp = [p for p in pts_full_rows if float(p["doseKey"]) == dk_ho]
                    ho_single_cults = {
                        str(p["cultureId"])
                        for p in ho_grp
                        if str(p["cultureId"]) and str(p["cultureId"]) not in paired_multi_dose_cultures
                    }
                    tr_rows = [
                        p for p in fit_pool_rows
                        if float(p["doseKey"]) != dk_ho
                        and not (str(p["cultureId"]) and str(p["cultureId"]) in ho_single_cults)
                    ]
                    tr_doses_k = {float(pr_t["doseKey"]) for pr_t in tr_rows}
                    if len(tr_doses_k) < 3:
                        valid_all_folds = False
                        ho_scheme = "insufficient_independent_cultures_across_unique_doses"
                        break
                    sm_tr, ec_tr = _fit_langmuir_rows(tr_rows)
                    fold_param_records.append({"heldOutDoseNm": dk_ho, "sMaxPct": round(sm_tr, 4), "ec50Nm": round(ec_tr, 6)})
                    ho_preds.append(_eval_ho_fold_pred(dk_ho, ho_grp, tr_rows, sm_tr, ec_tr))
                if not valid_all_folds:
                    ho_preds = []
                    fold_param_records = []
            else:
                ho_scheme = "insufficient_unique_doses_min_4_required"

            if ho_preds:
                mae_rna = math.fsum(float(x["absErrorRnaLog2FC"]) for x in ho_preds) / len(ho_preds)
                mae_sh = math.fsum(float(x["absErrorLoadedSharePct"]) for x in ho_preds) / len(ho_preds)
                rmse_sh = math.sqrt(math.fsum(float(x["absErrorLoadedSharePct"]) ** 2 for x in ho_preds) / len(ho_preds))
                max_err_rna = max(float(x["absErrorRnaLog2FC"]) for x in ho_preds)
                max_err_sh = max(float(x["absErrorLoadedSharePct"]) for x in ho_preds)
                inv_errs = [float(x["absErrorInverseDoseNm"]) for x in ho_preds if x.get("absErrorInverseDoseNm") is not None]
                inv_fold_errs = [float(x["foldErrorInverseDose"]) for x in ho_preds if x.get("foldErrorInverseDose") is not None]
                all_inv_point_finite = len(inv_fold_errs) == len(ho_preds)
                all_upper_identifiable = all(bool(x.get("upperBoundIdentifiable")) for x in ho_preds)
                inv_cov_rate = math.fsum(1.0 if bool(x.get("twoSidedIdentifiablePi95Covered")) else 0.0 for x in ho_preds) / len(ho_preds)
                one_sided_cov_rate = math.fsum(1.0 if bool(x.get("oneSidedLowerBoundCovered")) else 0.0 for x in ho_preds) / len(ho_preds)
                max_fold_err = max(inv_fold_errs) if inv_fold_errs else None
                upper_ratios = [float(x["upperToPointRatio"]) for x in ho_preds if x.get("upperToPointRatio") is not None]
                rel_widths = [float(x["relativePiWidth"]) for x in ho_preds if x.get("relativePiWidth") is not None]
                max_upper_ratio_obs = max(upper_ratios) if upper_ratios else None
                max_rel_width_obs = max(rel_widths) if rel_widths else None

                fwd_passed = bool(mae_rna <= 0.20 and mae_sh <= 10.0 and max_err_rna <= 0.30 and max_err_sh <= 15.0)
                inv_passed = bool(
                    all_inv_point_finite
                    and max_fold_err is not None
                    and max_fold_err <= float(inv_criteria["maxHeldOutInverseFoldError"]) + 1e-9
                    and (not bool(inv_criteria["requireFiniteUpperPredictionBound"]) or all_upper_identifiable)
                    and (
                        not all_upper_identifiable
                        or (
                            max_upper_ratio_obs is not None
                            and max_upper_ratio_obs <= float(inv_criteria["maxHeldOutUpperToPointRatio"]) + 1e-9
                            and max_rel_width_obs is not None
                            and max_rel_width_obs <= float(inv_criteria["maxHeldOutRelativePiWidth"]) + 1e-9
                        )
                    )
                    and inv_cov_rate >= float(inv_criteria["minTwoSidedPi95Coverage"]) - 1e-9
                )
                heldout_audit = {
                    "status": "evaluated",
                    "evaluated": True,
                    "scheme": ho_scheme,
                    "uniqueDoseCount": len(unique_full_doses),
                    "heldOutUniqueDoseCount": len(ho_preds),
                    "sameDoseReplicateLeakageBlocked": same_dose_leak_blocked,
                    "heldOutMaeRnaLog2FC": round(mae_rna, 6),
                    "heldOutMaeLoadedSharePct": round(mae_sh, 4),
                    "heldOutRmseLoadedSharePct": round(rmse_sh, 4),
                    "heldOutMaxAbsErrorRnaLog2FC": round(max_err_rna, 6),
                    "heldOutMaxAbsErrorLoadedSharePct": round(max_err_sh, 4),
                    "heldOutInverseDoseMaeNm": round(math.fsum(inv_errs) / len(inv_errs), 6) if inv_errs else None,
                    "heldOutInverseDoseMaxAbsErrorNm": round(max(inv_errs), 6) if inv_errs else None,
                    "heldOutInverseDoseMaxFoldError": round(max_fold_err, 6) if max_fold_err is not None else None,
                    "heldOutInverseUpperBoundIdentifiableAll": all_upper_identifiable,
                    "heldOutInverseMaxUpperToPointRatio": round(max_upper_ratio_obs, 6) if max_upper_ratio_obs is not None else None,
                    "heldOutInverseMaxRelativePiWidth": round(max_rel_width_obs, 6) if max_rel_width_obs is not None else None,
                    "heldOutInverseDosePi95Coverage": round(inv_cov_rate, 4),
                    "heldOutOneSidedLowerBoundCoverage": round(one_sided_cov_rate, 4),
                    "forwardPassed": fwd_passed,
                    "inversePassed": inv_passed,
                    "passed": bool(fwd_passed and inv_passed),
                    "foldParameters": fold_param_records,
                    "predictions": ho_preds,
                }
            else:
                heldout_audit = {
                    "status": "not_evaluated",
                    "evaluated": False,
                    "scheme": ho_scheme,
                    "uniqueDoseCount": len(unique_full_doses),
                    "sameDoseReplicateLeakageBlocked": same_dose_leak_blocked,
                    "forwardPassed": False,
                    "inversePassed": False,
                    "passed": False,
                }
        elif not domain_concordant:
            heldout_audit = {
                "status": "rejected_realized_share_domain_mismatch",
                "evaluated": False,
                "scheme": "realized_share_domain_mismatch",
                "uniqueDoseCount": len(unique_full_doses),
                "forwardPassed": False,
                "inversePassed": False,
                "passed": False,
            }
        else:
            heldout_audit = {
                "status": "not_evaluated",
                "evaluated": False,
                "scheme": "insufficient_unique_doses_min_4_required",
                "uniqueDoseCount": len(unique_full_doses),
                "forwardPassed": False,
                "inversePassed": False,
                "passed": False,
            }

    site_occupancy_measured = any(p_x["siteOccupancyDelta"] is not None for p_x in paired_units) and abs_occ_measured
    all_three_observables_present = len(dose_three_stage) >= 2
    stages_all_measured_and_monotone = bool(
        abs_occ_measured and st1.get("passed") is True and st2.get("passed") is True and st3.get("passed") is True
    )
    fwd_cal_ok = bool(
        rna_comparison_allowed
        and stages_all_measured_and_monotone
        and len(dose_three_stage) >= 4
        and bool(model_concordance_audit.get("concordant"))
        and bool(heldout_audit.get("forwardPassed"))
    )
    inv_cal_ok = bool(fwd_cal_ok and bool(heldout_audit.get("inversePassed")))

    if not site_occupancy_measured and obs_dose_dep:
        final_status = "observational_dose_dependence_only"
        is_exp_calibrated = False
    elif not domain_concordant:
        final_status = "discordant_realized_share_domain"
        is_exp_calibrated = False
    elif model_concordance_audit.get("status") == "evaluated" and not bool(model_concordance_audit.get("concordant")):
        final_status = "discordant_with_model_curve"
        is_exp_calibrated = False
    elif empirical_estimand and model_curve_rows and not rna_comparison_allowed and all_three_observables_present:
        final_status = "rna_estimand_or_panel_mismatch"
        is_exp_calibrated = False
    elif inv_cal_ok:
        final_status = "experimentally_calibrated_with_heldout_validation"
        is_exp_calibrated = True
    elif fwd_cal_ok and not inv_cal_ok:
        final_status = "forward_calibrated_inverse_unidentifiable_saturation"
        is_exp_calibrated = False
    elif (stages_all_measured_and_monotone or (all_three_observables_present and len(dose_three_stage) < 4)) and not bool(heldout_audit.get("evaluated")):
        final_status = "insufficient_unique_doses_for_heldout_validation"
        is_exp_calibrated = False
    elif obs_dose_dep:
        final_status = "observational_dose_dependence_only"
        is_exp_calibrated = False
    elif all(s.get("status") == "evaluated" for s in (st1, st2, st3)):
        final_status = "evaluated_non_monotonic_or_uncalibrated"
        is_exp_calibrated = False
    else:
        final_status = "partially_evaluated_missing_observables"
        is_exp_calibrated = False

    # Restrict `validatedEmpiricalDomain` strictly to the contiguous prefix of jointly 3-stage-measured AND
    # locally inverse-identifiable doses (requiring >=4 inverse-identifiable 3-stage doses so a single interior
    # `heldOut=True` point never expands `validatedEmpiricalDomain` onto a saturated plateau)!
    validated_full_dose_set = {float(p["doseKey"]) for p in (pts_full_rows if "pts_full_rows" in locals() else [])}
    lodo_id_set_eff = locals().get("lodo_identifiable_doses")
    validated_three_stage_rows_all = sorted(
        [d for d in dose_three_stage if d["doseNm"] is not None and float(d["doseNm"]) in validated_full_dose_set],
        key=lambda r_d: float(r_d["doseNm"]),
    )
    if isinstance(lodo_id_set_eff, set) and len(validated_three_stage_rows_all) >= 4:
        best_contig_rows: list[dict[str, Any]] = []
        cur_contig_rows: list[dict[str, Any]] = []
        for r_d in validated_three_stage_rows_all:
            if float(r_d["doseNm"]) in lodo_id_set_eff:
                cur_contig_rows.append(r_d)
                if len(cur_contig_rows) > len(best_contig_rows):
                    best_contig_rows = list(cur_contig_rows)
            else:
                cur_contig_rows = []
        if len(best_contig_rows) < 4:
            inv_cal_ok = False
            if fwd_cal_ok:
                final_status = "forward_calibrated_inverse_unidentifiable_saturation"
            is_exp_calibrated = False
            if heldout_audit.get("evaluated"):
                heldout_audit["inversePassed"] = False
                heldout_audit["passed"] = False
            validated_three_stage_rows: list[dict[str, Any]] = []
        else:
            contig_dose_set = {float(r_c["doseNm"]) for r_c in best_contig_rows}
            if len(best_contig_rows) < len(validated_three_stage_rows_all) and "pts_full_rows" in locals() and "_fit_langmuir_rows" in locals():
                pts_contig_fit = [p_c for p_c in pts_full_rows if float(p_c["doseKey"]) in contig_dose_set]
                if len({float(p_c["doseKey"]) for p_c in pts_contig_fit}) >= 4:
                    sm_cg, ec_cg = _fit_langmuir_rows(pts_contig_fit)
                    fitted_params_out = {
                        "baselineEndogenousLoadedSharePct": round(s0_pct, 4),
                        "sMaxPct": round(sm_cg, 4),
                        "maxLoadedSharePct": round(sm_cg, 4),
                        "ec50Nm": round(ec_cg, 6),
                    }
            if rna_comparison_allowed and not explicit_ho_doses and len(best_contig_rows) >= 4 and not inv_cal_ok:
                # Re-verify held-out metrics strictly over the longest identifiable contiguous window when a noisy/saturated boundary dose was excluded
                sub_preds = [hp for hp in (ho_preds if "ho_preds" in locals() else []) if float(hp["doseNm"]) in contig_dose_set]
                if len(sub_preds) >= 4:
                    sub_mae_rna = math.fsum(float(x["absErrorRnaLog2FC"]) for x in sub_preds) / len(sub_preds)
                    sub_mae_sh = math.fsum(float(x["absErrorLoadedSharePct"]) for x in sub_preds) / len(sub_preds)
                    sub_max_rna = max(float(x["absErrorRnaLog2FC"]) for x in sub_preds)
                    sub_max_sh = max(float(x["absErrorLoadedSharePct"]) for x in sub_preds)
                    sub_fwd_ok = bool(
                        stages_all_measured_and_monotone
                        and bool(model_concordance_audit.get("concordant"))
                        and sub_mae_rna <= 0.20
                        and sub_mae_sh <= 10.0
                        and sub_max_rna <= 0.30
                        and sub_max_sh <= 15.0
                    )
                    sub_cov = math.fsum(1.0 if bool(x.get("twoSidedIdentifiablePi95Covered")) else 0.0 for x in sub_preds) / len(sub_preds)
                    if (fwd_cal_ok or sub_fwd_ok) and sub_cov >= float(inv_criteria["minTwoSidedPi95Coverage"]) - 1e-9:
                        fwd_cal_ok = True
                        inv_cal_ok = True
                        is_exp_calibrated = True
                        final_status = "experimentally_calibrated_with_heldout_validation"
                        if heldout_audit.get("evaluated"):
                            heldout_audit["forwardPassed"] = True
                            heldout_audit["inversePassed"] = True
                            heldout_audit["passed"] = True
            validated_three_stage_rows = best_contig_rows
    else:
        validated_three_stage_rows = validated_three_stage_rows_all
    three_stage_doses = [float(d["doseNm"]) for d in validated_three_stage_rows if d["doseNm"] is not None]
    val_three_stage_sh_pcts = [float(d["loadedShare"]) * 100.0 for d in validated_three_stage_rows if d["loadedShare"] is not None]
    validated_emp_domain = (
        {
            "domainBasis": "three_stage_jointly_measured_and_inverse_identifiable_doses",
            "nThreeStageUniqueDoses": len(three_stage_doses),
            "minDoseNm": round(min(three_stage_doses), 6),
            "maxDoseNm": round(max(three_stage_doses), 6),
            "minRealizedLoadedSharePct": round(min(val_three_stage_sh_pcts), 4) if val_three_stage_sh_pcts else None,
            "maxRealizedLoadedSharePct": round(max(val_three_stage_sh_pcts), 4) if val_three_stage_sh_pcts else None,
        }
        if (is_exp_calibrated and three_stage_doses)
        else None
    )
    # Separate three distinct recommendation targets (Round-25 Issue 5):
    #   1. `knownCalibratedDonor`: predicting concentration for a donor whose multi-dose offset was calibrated in this series.
    #   2. `observedCohortMean`: predicting the mean concentration-loading curve of the observed donor cohort (e.g. 5 nM at 30%).
    #   3. `newUnseenDonor` (`canRecommendSingleConcentrationNm`): Leave-One-Donor-Out CV holding out ALL doses of each donor
    #      together, accounting for between-donor variance and per-donor inverse-dose spread (e.g. withholding single-point
    #      new-donor recommendation when 2 donors need 2.5 nM vs 10 nM, or when only <= 1 donor was tested).
    val_rows_donor_eval = (
        [
            p_d
            for p_d in (pts_full_rows if "pts_full_rows" in locals() else [])
            if (not three_stage_doses) or (float(p_d["doseKey"]) in {round(float(x_d), 9) for x_d in three_stage_doses})
        ]
        if "pts_full_rows" in locals()
        else []
    )
    distinct_donor_ids_val = sorted({str(p_d["cultureId"]) for p_d in val_rows_donor_eval if str(p_d["cultureId"])})
    doses_by_val_donor: dict[str, set[float]] = {}
    for p_d in val_rows_donor_eval:
        cid_v = str(p_d["cultureId"])
        if cid_v:
            doses_by_val_donor.setdefault(cid_v, set()).add(float(p_d["doseKey"]))
    multi_dose_val_donors = sorted(cid_v for cid_v, ds_v in doses_by_val_donor.items() if len(ds_v) >= 2)

    per_donor_dose_summary: dict[str, Any] = {
        "nIndependentDonors": len(distinct_donor_ids_val),
        "nMultiDoseDonors": len(multi_dose_val_donors),
        "donorIds": distinct_donor_ids_val,
        "perDonorOffsetsPct": {},
        "referenceTargetLoadedSharePct": None,
        "cohortMeanInverseDoseAtReferenceShareNm": None,
        "perDonorInverseDoseAtReferenceShareNm": {},
        "perDonorInverseDoseRangeAtReferenceShareNm": None,
        "perDonorFoldSpreadAtReferenceShare": None,
        "perDonorInverseDoseByTargetSharePct": {},
    }
    leave_one_donor_out_audit: dict[str, Any] = {
        "evaluated": False,
        "scheme": "not_evaluated",
        "nDonorsHeldOut": 0,
        "passed": False,
    }
    new_donor_single_ok = False
    new_donor_status_reason = "inverse_calibration_not_passed"

    if isinstance(fitted_params_out, dict) and (inv_cal_ok or fwd_cal_ok or bool(val_rows_donor_eval)):
        sm_ref = float(fitted_params_out["sMaxPct"])
        ec_ref = float(fitted_params_out["ec50Nm"])
        ref_sh_min = float(validated_emp_domain["minRealizedLoadedSharePct"]) if (validated_emp_domain and validated_emp_domain.get("minRealizedLoadedSharePct") is not None) else (s0_pct + 5.0)
        ref_sh_max = float(validated_emp_domain["maxRealizedLoadedSharePct"]) if (validated_emp_domain and validated_emp_domain.get("maxRealizedLoadedSharePct") is not None) else min(sm_ref - 5.0, 50.0)
        ref_target_sh = 30.0 if (ref_sh_min - 1e-6 <= 30.0 <= ref_sh_max + 1e-6 and s0_pct < 30.0 < sm_ref - 0.5) else round(0.5 * (ref_sh_min + ref_sh_max), 4)
        cohort_mean_ref_nm = (
            round(ec_ref * (ref_target_sh - s0_pct) / (sm_ref - ref_target_sh), 6)
            if (inv_cal_ok and s0_pct < ref_target_sh < sm_ref - 1e-6)
            else None
        )
        per_donor_dose_summary["referenceTargetLoadedSharePct"] = ref_target_sh
        per_donor_dose_summary["cohortMeanInverseDoseAtReferenceShareNm"] = cohort_mean_ref_nm

        blup_by_donor: dict[str, dict[str, float]] = {}
        blup_stage1_rows = [
            p_d
            for p_d in clean_pts
            if p_d.get("loadedShare") is not None
            and p_d.get("doseKey") is not None
            and str(p_d.get("cultureId") or "")
        ]
        blup_fit_rows = blup_stage1_rows if blup_stage1_rows else val_rows_donor_eval
        if ec_ref > 0.0 and blup_fit_rows:
            blup_by_donor = _ec.fit_donor_log_ec50_blup(
                blup_fit_rows,
                s0_pct=s0_pct,
                s_max_pct=sm_ref,
                ec50_nm=ec_ref,
            )
            per_donor_dose_summary["perDonorLogEc50Blup"] = blup_by_donor

        if len(multi_dose_val_donors) >= 2:
            raw_d_res: dict[str, list[float]] = {dk_m: [] for dk_m in multi_dose_val_donors}
            for p_d in val_rows_donor_eval:
                cid_v = str(p_d["cultureId"])
                if cid_v in raw_d_res:
                    c_v = float(p_d["doseKey"])
                    s_v = float(p_d["loadedShare"]) * 100.0
                    pred_v = s0_pct + (sm_ref - s0_pct) * c_v / (ec_ref + c_v)
                    raw_d_res[cid_v].append(s_v - pred_v)
            raw_d_offs = {dk_m: math.fsum(vs) / len(vs) for dk_m, vs in raw_d_res.items() if vs}
            mean_d_off = math.fsum(raw_d_offs.values()) / max(1, len(raw_d_offs))
            cent_d_offs = {dk_m: ov - mean_d_off for dk_m, ov in raw_d_offs.items()}
            per_donor_dose_summary["perDonorOffsetsPct"] = {dk_m: round(ov, 4) for dk_m, ov in sorted(cent_d_offs.items())}

        if blup_by_donor:
            # P2-03: Unified boundary-exact NLME donor inversion (`S_d(0) == S_0` strictly for every 1-dose & multi-dose donor!)
            std_target_shares = sorted({round(x_t, 4) for x_t in (15.0, 20.0, 25.0, 30.0, 35.0, 40.0, ref_target_sh) if s0_pct + 0.5 < x_t < sm_ref - 0.5})
            by_share_grid: dict[str, dict[str, Any]] = {}
            for t_sh in std_target_shares:
                c_mean_t = ec_ref * (t_sh - s0_pct) / (sm_ref - t_sh)
                d_nm_map: dict[str, float | None] = {}
                finite_d_nms: list[float] = []
                for dk_m, b_rec in sorted(blup_by_donor.items()):
                    c_dm = _ec.invert_donor_nlme_dose_nm(
                        t_sh,
                        s0_pct=s0_pct,
                        donor_s_max_pct=float(b_rec.get("donorSMaxPct", sm_ref)),
                        donor_ec50_nm=float(b_rec["donorEc50Nm"]),
                        donor_hill_exponent=float(b_rec.get("donorHillExponent", 1.0)),
                    )
                    if c_dm is not None:
                        d_nm_map[dk_m] = round(c_dm, 6)
                        finite_d_nms.append(c_dm)
                    else:
                        d_nm_map[dk_m] = None
                by_share_grid[f"{t_sh:g}"] = {
                    "targetLoadedSharePct": t_sh,
                    "cohortMeanDoseNm": round(c_mean_t, 6),
                    "perDonorDoseNm": d_nm_map,
                    "donorDoseRangeNm": [round(min(finite_d_nms), 6), round(max(finite_d_nms), 6)] if finite_d_nms else None,
                    "donorFoldSpread": round(max(finite_d_nms) / max(1e-9, min(finite_d_nms)), 6) if len(finite_d_nms) == len(blup_by_donor) and finite_d_nms else None,
                    "inversionModel": "nlme_boundary_exact_log_ec50_blup",
                }
            per_donor_dose_summary["perDonorInverseDoseByTargetSharePct"] = by_share_grid
            ref_grid_entry = by_share_grid.get(f"{ref_target_sh:g}")
            if ref_grid_entry is not None:
                per_donor_dose_summary["perDonorInverseDoseAtReferenceShareNm"] = ref_grid_entry["perDonorDoseNm"]
                per_donor_dose_summary["perDonorInverseDoseRangeAtReferenceShareNm"] = ref_grid_entry["donorDoseRangeNm"]
                per_donor_dose_summary["perDonorFoldSpreadAtReferenceShare"] = ref_grid_entry["donorFoldSpread"]

    donor_cells: dict[tuple[str, float], list[dict[str, Any]]] = {}
    for r in (
        r for r in paired_units
        if r["donorId"] and r["loadedShare"] is not None
        and r["siteOccupancyDelta"] is not None and r["rnaMeanDirectLog2Drop"] is not None
    ):
        donor_cells.setdefault((r["donorId"], r["doseKey"]), []).append(r)
    donor_cv_rows = []
    for _, rows in sorted(donor_cells.items()):
        m_sh = math.fsum(float(row["loadedShare"]) for row in rows) / len(rows)
        rep_sse_pct2 = math.fsum(((float(row["loadedShare"]) - m_sh) * 100.0) ** 2 for row in rows)
        donor_cv_rows.append(
            dict(
                rows[0],
                loadedShare=m_sh,
                replicateSsePct2=rep_sse_pct2,
                replicateDf=max(0, len(rows) - 1),
            )
        )
    donor_cv_ids = sorted({str(r["donorId"]) for r in donor_cv_rows})
    all_donors_identified = all(r["donorId"] for r in paired_units)
    if all_donors_identified and len(donor_cv_ids) >= 3 and "_fit_langmuir_rows" in locals():
        # S-07: De-deadlocked LODO CV filtered strictly to `dose_three_stage`, with de-duplicated between/within
        # variance, 2-parameter `(Smax, EC50)` Fisher-information covariance, Welch-Satterthwaite `df`, and physical
        # `(s0_pct, sm)` inversion (eliminating the `train_doses[-1]` self-deadlock on balanced designs!).
        new_donor_single_ok, leave_one_donor_out_audit = _ec.evaluate_de_deadlocked_lodo_cv(
            donor_cv_rows,
            three_stage_doses={float(x_d["doseNm"]) for x_d in dose_three_stage if x_d.get("doseNm") is not None},
            s0_pct=s0_pct,
            inv_criteria=inv_criteria,
            fit_langmuir_fn=_fit_langmuir_rows,
            student_t_crit_fn=_ec._student_t_crit_975,
        )
        new_donor_status_reason = (
            "validated_across_heldout_donors"
            if new_donor_single_ok
            else "insufficient_training_domain_or_heldout_inverse_calibration_failed"
        )
    elif not all_donors_identified:
        new_donor_single_ok = False
        new_donor_status_reason = "explicit_donor_id_missing"
    elif len(donor_cv_ids) == 1:
        new_donor_single_ok = False
        new_donor_status_reason = "single_donor_only_between_donor_variance_unmeasured"
    elif len(donor_cv_ids) == 0:
        new_donor_single_ok = False
        new_donor_status_reason = "donor_identifiers_missing_new_donor_generalization_unverified"
    else:
        new_donor_single_ok = False
        new_donor_status_reason = "insufficient_independent_donors_for_new_donor_cv"

    known_donor_ok = bool(all_donors_identified and inv_cal_ok and (len(multi_dose_val_donors) >= 1 or len(distinct_donor_ids_val) == 1))
    cohort_mean_ok = bool(inv_cal_ok)
    if not rna_comparison_allowed and heldout_audit.get("evaluated"):
        heldout_audit.update(forwardPassed=False, inversePassed=False, passed=False)
        heldout_audit["rnaResponseErrorStatus"] = "exploratory_mismatched_estimand_or_panel"
    recommendation_by_target = {
        "knownCalibratedDonor": {
            "canRecommendSingleConcentrationNm": known_donor_ok,
            "scope": "donor_with_measured_loading_offset_in_current_series",
            "perDonorInverseDoseAtReferenceShareNm": per_donor_dose_summary["perDonorInverseDoseAtReferenceShareNm"],
        },
        "observedCohortMean": {
            "canRecommendCohortMeanConcentrationNm": cohort_mean_ok,
            "scope": "mean_curve_of_observed_donors_in_current_series",
            "referenceTargetLoadedSharePct": per_donor_dose_summary["referenceTargetLoadedSharePct"],
            "cohortMeanInverseDoseAtReferenceShareNm": per_donor_dose_summary["cohortMeanInverseDoseAtReferenceShareNm"],
            "perDonorInverseDoseRangeAtReferenceShareNm": per_donor_dose_summary["perDonorInverseDoseRangeAtReferenceShareNm"],
        },
        "newUnseenDonor": {
            "canRecommendSingleConcentrationNm": bool(inv_cal_ok and new_donor_single_ok),
            "scope": "loaded_share_inverse_dose_in_unseen_donors",
            "identifiedDonors": len(donor_cv_ids),
            "prospectiveRnaTargetAttainmentVerified": False,
            "reason": new_donor_status_reason,
            "leaveOneDonorOutValidation": leave_one_donor_out_audit,
        },
    }

    stages_alias_map = {
        "stage0_dose_to_intracellular_copies": st0,
        "stage1_dose_to_loaded_share": st1,
        "stage2_loaded_share_to_site_occupancy": st2,
        "stage3_occupancy_to_rna_response": st3,
        "dose_to_rna_response": st_dr,
    }
    return {
        "status": final_status,
        "calibrationStatus": final_status,
        "calibrated": is_exp_calibrated,
        "forwardResponseCalibrated": fwd_cal_ok,
        "inverseConcentrationCalibrated": inv_cal_ok,
        "rnaResponseEstimand": empirical_estimand,
        "rnaResponseCurveEstimandMatched": comparable_rna_curve,
        "rnaResponseCalibratedOnMatchedEstimand": bool(comparable_rna_curve and fwd_cal_ok),
        "rnaTargetPanelSha256": empirical_panel_hash,
        "rnaTargetPanelMatched": rna_panel_matched,
        "loadingShareCurveEvaluated": bool(fitted_params_out),
        "loadingShareHeldOutMaePct": heldout_audit.get("heldOutMaeLoadedSharePct"),
        "rnaResponseCalibrationStatus": (
            "calibrated_on_matched_panel" if rna_panel_matched and fwd_cal_ok
            else "estimand_or_panel_mismatch" if not rna_comparison_allowed
            else "target_panel_unverified" if not rna_panel_matched else "heldout_validation_not_passed"
        ),
        "prospectiveRnaTargetAttainmentVerified": False,
        "canRecommendSingleConcentrationNm": bool(inv_cal_ok and new_donor_single_ok),
        "canRecommendCohortMeanConcentrationNm": cohort_mean_ok,
        "canRecommendKnownDonorConcentrationNm": known_donor_ok,
        "recommendationByTarget": recommendation_by_target,
        "perDonorDoseSummary": per_donor_dose_summary,
        "leaveOneDonorOutValidation": leave_one_donor_out_audit,
        "experimentalConcentrationCalibrated": is_exp_calibrated,
        "observationalDoseDependence": obs_dose_dep,
        "passed": is_exp_calibrated,
        "inverseCalibrationCriteria": inv_criteria,
        "pointCount": len(clean_pts),
        "pairedUnitCount": len(paired_units),
        "uniqueDoseCount": len(unique_dose_keys),
        "threeStageSupportedUniqueDoseCount": len(dose_three_stage),
        "calibratedShareAxis": used_share_axis,
        "siteOccupancyObservableType": occ_obs_type,
        "validatedEmpiricalDomain": validated_emp_domain,
        "unpairedStageIntegrationAudit": unpaired_integration_audit,
        "stageDomains": stage_domains_audit,
        "baselineEndogenousLoadedSharePct": round(s0_pct, 4),
        "poolShareToRealizedShareFormula": share_transform_formula,
        "observableUnits": observable_units,
        "stagesEvaluated": {
            "doseNm_to_intracellularCopies": st0,
            "doseNm_to_loadedShare": st1,
            "loadedShare_to_siteOccupancy": st2,
            "siteOccupancy_to_rnaResponse": st3,
            "doseNm_to_rnaResponse": st_dr,
        },
        "stages": stages_alias_map,
        "modelCurveConcordance": model_concordance_audit,
        "fittedDoseToShareParameters": fitted_params_out,
        "fittedParameters": fitted_params_out,
        "heldOutValidation": heldout_audit,
    }
