"""Exact 2^3 Shapley Competition Rewiring Decomposition (SCRD) Across Cell States (`P2-4`, `Proposal B`).

Quantifies WHY an identical miRNA perturbation rewires target responses—including paradoxical Tug-of-War
sign inversions (`D_g` direct repression vs. `C_g` endogenous RISC eviction derepression)—across two single-cell,
spatial, or bulk cell states `A` and `B`:
  - Restricts rewiring inference strictly to co-expressed genes `G_{A cap B}` (`TPM >= min_expressed_tpm` in BOTH states),
    eliminating the unexpressed-gene zero-imputation false-positive bug (`Reviewer B`).
  - Evaluates the exact `2^3 = 8` counterfactual equilibrium cube over:
      `M`: Endogenous competing miRNome composition
      `T`: Background mRNA sponge transcriptome pool
      `R`: Effective intracellular `AGO2:mRNA` stoichiometry ratio `rho` (Empirical-Bayes smoothed)
  - Computes closed-form Shapley attributions `phi_g^(M) + phi_g^(T) + phi_g^(R) == f_g(theta_B) - f_g(theta_A)`
    (exact zero additivity residual!), pairwise Shapley synergy interactions `I_g^(M,T), I_g^(M,R), I_g^(T,R)`,
    barycentric ternary coordinates, and a CSP-strict standalone SVG visualization (`render_cell_state_rewiring_svg`).
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import contextlib
import html
import math
import multiprocessing as mp
import os
from pathlib import Path
import sqlite3
from typing import Any

from mirage_core import MODEL_VERSION
from mirage_core.atlas_sidecar import resolve_effective_stoichiometry_ratio
from mirage_core.biophysics import (
    CALIBRATED_DEGRADATION_GAIN,
    CALIBRATED_INDIRECT_GAIN,
    calibrate_gene_channels,
)
from mirage_core.io_sqlite import open_readonly_sqlite
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, resolve_preset_options

try:
    import numpy as np  # type: ignore

    HAS_NUMPY = True
except ImportError:  # pragma: no cover
    np = None  # type: ignore
    HAS_NUMPY = False


def compute_empirical_bayes_ago2_stoichiometry(
    rna_tpm_by_state: dict[str, dict[str, float]],
    *,
    base_stoichiometry_ratio: float = 0.048,
    prior_strength_kappa: float = 0.25,
) -> dict[str, float]:
    """Smooth Empirical-Bayes shrinkage estimator of per-state `stoichiometryRatio` eliminating the `score == 0` jump (`Reviewer B`)."""
    raw_scores: dict[str, float] = {}
    for st, tpm_d in rna_tpm_by_state.items():
        sc = (
            max(0.0, float(tpm_d.get("AGO2", 0.0) or 0.0))
            + 0.4 * max(0.0, float(tpm_d.get("AGO1", 0.0) or 0.0))
            + 0.3 * max(0.0, float(tpm_d.get("TNRC6A", 0.0) or 0.0))
        )
        raw_scores[st] = sc
    pos_vals = sorted(v for v in raw_scores.values() if v > 0.0)
    ref_med = pos_vals[len(pos_vals) // 2] if pos_vals else 0.0
    if ref_med <= 0.0:
        return {st: round(float(base_stoichiometry_ratio), 6) for st in rna_tpm_by_state}
    kap = max(0.05, float(prior_strength_kappa))
    out: dict[str, float] = {}
    for st, sc in raw_scores.items():
        # Continuous monotone shrinkage: at `sc == 0`, shrinks smoothly to `kap / (1 + kap)` (clamped >= 0.35), NEVER jumping to 1.0!
        rel = (sc + kap * ref_med) / ((1.0 + kap) * ref_med)
        rel_clamped = max(0.35, min(2.50, rel))
        out[st] = round(float(base_stoichiometry_ratio) * rel_clamped, 6)
    return out


def _resolve_profile_id_fast(conn: sqlite3.Connection, tissue: str, condition: str) -> int:
    row = conn.execute(
        "SELECT profile_id FROM expression_profile WHERE lower(tissue_code) = ? AND lower(condition) = ? LIMIT 1",
        (str(tissue or "liver").strip().lower(), str(condition or "normal").strip().lower()),
    ).fetchone()
    if row is not None:
        return int(row[0])
    row_t = conn.execute(
        "SELECT profile_id FROM expression_profile WHERE lower(tissue_code) = ? LIMIT 1",
        (str(tissue or "liver").strip().lower(),),
    ).fetchone()
    if row_t is not None:
        return int(row_t[0])
    row_any = conn.execute("SELECT profile_id FROM expression_profile ORDER BY profile_id ASC LIMIT 1").fetchone()
    if row_any is None:
        return 0
    return int(row_any[0])


def _normalize_mirna_input_in_memory(
    conn: sqlite3.Connection,
    mirna_input: dict[str, float] | str,
    loading_mode: str,
) -> tuple[dict[str, float], dict[str, float]]:
    from mirage_core import engine_core as A

    alias_map = A.read_alias_map(conn)
    raw_w: dict[str, float] = {}
    if isinstance(mirna_input, str):
        parsed_rows, _ = A.parse_mirna_table(mirna_input, alias_map)
        for r_m in parsed_rows:
            raw_w[r_m.canonical_name] = raw_w.get(r_m.canonical_name, 0.0) + float(r_m.value)
    else:
        pos_items = [(str(k).strip(), float(v)) for k, v in mirna_input.items() if str(k).strip() and float(v) > 0.0]
        if not pos_items:
            raise ValueError("No valid miRNA expression rows were found.")
        table_raw_lower = {A.name_key(k_r) for k_r, _ in pos_items}
        for raw_name, val in pos_items:
            cans, matched = A.normalize_mirna_names(raw_name, alias_map, table_raw_lower=table_raw_lower)
            if matched and cans:
                sh = val / float(len(cans))
                for cm in cans:
                    raw_w[cm] = raw_w.get(cm, 0.0) + sh
        if not raw_w:
            raise ValueError("No valid miRNA expression rows were found.")
    cal_w = A.calibrate_mirna_weights_for_ago2(conn, raw_w, loading_mode)
    return raw_w, cal_w


def _eval_counterfactual_corner_in_memory(
    conn: sqlite3.Connection,
    db_path: Path,
    *,
    profile_id: int,
    raw_mirna_weights: dict[str, float],
    cal_mirna_weights: dict[str, float],
    baseline_rna: dict[str, float],
    precomp_mrna: tuple[dict[str, dict[str, Any]], dict[str, int]],
    stoichiometry_ratio: float,
    perturbed_mirna: str,
    effect: str,
    tissue: str,
    preset_opts: dict[str, Any],
    tf_cascade_mode: str,
    initial_f_free_a: dict[str, float] | None = None,
    initial_f_free_b: dict[str, float] | None = None,
    precomputed_plan: dict[str, Any] | None = None,
    precomputed_direct_genes: set[str] | None = None,
    co_expressed_set: set[str] | None = None,
) -> tuple[dict[str, dict[str, float]], dict[str, float], dict[str, float]]:
    """Solve one vertex of the `2^3` counterfactual equilibrium cube completely in memory on a single SQLite connection (`R-14`, `P0-5`)."""
    from mirage_core import engine_core as A

    loading_mode = str(preset_opts.get("ago2LoadingMode") or "calibrated")
    matching_mode = str(preset_opts.get("matchingMode") or "continuous_langmuir")
    max_mrna = int(preset_opts.get("maxMrnaMolecules", 250_000))
    eff_rho = max(1e-4, float(stoichiometry_ratio))
    max_mirna = max(100, int(round(max_mrna * eff_rho)))
    active_frac = float(preset_opts.get("activeMirnaFraction", 0.85))
    rep_strength = float(preset_opts.get("repressionStrength", 0.8))
    rep_mode = str(preset_opts.get("repressionMode", "cooperative"))
    rank_beta = float(preset_opts.get("rankCouplingBeta", 1.5))
    pool_mode = str(preset_opts.get("ago2PoolMode", "proportional"))
    surv_formula = str(preset_opts.get("continuousSurvivalFormula", "coupled_steady_state_kinetic"))
    close_mode = str(preset_opts.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt"))
    overlap_mode = str(preset_opts.get("siteOverlapMode", "competitive"))
    gap_nt = int(preset_opts.get("stericExclusionGapNt", 7))
    bg_sink = float(preset_opts.get("unindexedGuideBackgroundSinkCapacity", 0.35))
    apo_turn = float(preset_opts.get("apoAgo2TurnoverRatio", 2.5))
    cds_decoy = float(preset_opts.get("cdsDecoyDemandFraction", 0.30))
    sponge_frac = float(preset_opts.get("nonconservedSeedSpongeFraction", 0.25))
    post_eff_mode = str(preset_opts.get("postBindingEfficacyMode", "pure_context_orthogonal"))
    loc_acc_mode = str(preset_opts.get("localAccessibilityMode", "off"))
    amp_cal_mode = str(preset_opts.get("amplitudeCalibrationMode", "rate_space_kinetic_calibrated"))
    cal_direct_gain = float(preset_opts.get("calibrationDirectGain", CALIBRATED_DEGRADATION_GAIN))
    cal_indirect_gain = float(preset_opts.get("calibrationIndirectGain", CALIBRATED_INDIRECT_GAIN))
    cds_sp_ov = str(preset_opts.get("cdsSpongeOverlapMode", "non_overlapping_r07"))
    stoich_mode_opt = str(preset_opts.get("stoichiometryMode") or "fixed_canonical").strip().lower()
    eff_stoich_cal = eff_rho if stoich_mode_opt not in {"fixed_canonical", "fixed", "canonical", "off"} else None

    preset_obj = A.PERTURBATION_PRESETS[effect]
    plan = precomputed_plan or A.resolve_perturbation_plan_and_weights(
        conn,
        raw_mirna=perturbed_mirna,
        preset=preset_obj,
        perturb_family=False,
        raw_locus_id=None,
        parsed_locus_share=None,
        base_weights=cal_mirna_weights,
        raw_base_weights=raw_mirna_weights,
        ago2_loading_mode=loading_mode,
    )
    var_weights = dict(plan["variant_weights"])
    acc_fracs = plan.get("target_accessible_fractions")
    pert_members = list(plan.get("perturbed_members") or [plan["canonical"]])
    fam_members = list(plan.get("family_members") or pert_members)
    direction = str(plan.get("direction") or preset_obj.get("direction") or "up")

    if precomputed_direct_genes is not None:
        direct_genes = precomputed_direct_genes
    else:
        direct_fams = {fk for pm in pert_members for fk in A.target_families_for_mirna(conn, pm)}
        direct_genes = set()
        if direct_fams:
            placeholders = ",".join("?" for _ in direct_fams)
            for (gs_d,) in conn.execute(
                f"SELECT DISTINCT gene_symbol FROM target_prediction WHERE targetscan_family IN ({placeholders})",
                tuple(direct_fams),
            ):
                direct_genes.add(str(gs_d))

    cf_subset = (direct_genes & co_expressed_set) if co_expressed_set is not None else direct_genes
    _, tf_eta = A.parse_tf_cascade_eta(tf_cascade_mode, float(preset_obj.get("default_eta", 0.0)))
    is_cont_fast = tf_eta == 0.0 and matching_mode in {
        "continuous_langmuir",
        "loading_competition_only",
        "target_depletion_only",
        "no_competition",
    }
    base_w_sum = math.fsum(max(0.0, float(v)) for v in cal_mirna_weights.values())
    common_kw: dict[str, Any] = {
        "profile_id": profile_id,
        "input_type": "ngs",
        "matching_mode": matching_mode,
        "max_mirna_molecules": max_mirna,
        "max_mrna_molecules": max_mrna,
        "active_mirna_fraction": active_frac,
        "repression_strength": rep_strength,
        "repression_mode": rep_mode,
        "rank_coupling_beta": rank_beta,
        "ago2_pool_mode": pool_mode,
        "seed": 1,
        "baseline_tpm": baseline_rna,
        "raw_mirna_weights": raw_mirna_weights,
        "continuous_survival_formula": surv_formula,
        "close_site_interaction_mode": close_mode,
        "steric_exclusion_gap_nt": gap_nt,
        "unindexed_guide_background_sink": bg_sink,
        "base_mirna_weight_sum": base_w_sum,
        "site_overlap_mode": overlap_mode,
        "post_binding_efficacy_mode": post_eff_mode,
        "include_match_rows": False,
        "point_prediction_only": True,
        "skip_isoform_bounds_and_alloc": True,
        "skip_per_mirna_gene_maps": is_cont_fast,
        "cf_only_for_genes": cf_subset,
        "apo_ago2_turnover_ratio": apo_turn,
        "cds_decoy_demand_fraction": cds_decoy,
        "nonconserved_seed_sponge_fraction": sponge_frac,
        "precomputed_mrna_profile_and_ranks": precomp_mrna,
        "tissue_code": tissue,
        "local_accessibility_mode": loc_acc_mode,
        "cds_sponge_overlap_mode": cds_sp_ov,
    }
    sim_a = A.simulate_expression_profile(
        conn,
        mirna_weights=cal_mirna_weights,
        is_baseline_state=True,
        initial_f_free_by_guide=initial_f_free_a,
        **common_kw,
    )
    _, corr_r, data_a_map, _ = A.compute_correction_and_data_a(sim_a["expression_rows"])
    raw_sf = sim_a.get("survival_factor") or {}
    surv_a_map = {
        str(r["Gene_Symbol"]): float(
            raw_sf.get(str(r["Gene_Symbol"]), 1.0 / max(1.0, float(corr_r.get(str(r["Gene_Symbol"]), 1.0))))
        )
        for r in sim_a["expression_rows"]
    }
    ff_a = {
        str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
        for mk, vk in (sim_a.get("per_guide_equilibrium") or {}).items()
        if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
    }

    sim_b = A.simulate_expression_profile(
        conn,
        mirna_weights=var_weights,
        target_accessible_fractions=acc_fracs,
        is_baseline_state=False,
        baseline_subpop_calibration_by_gene=sim_a.get("baseline_subpop_calibration_by_gene"),
        initial_f_free_by_guide=(initial_f_free_b or ff_a),
        **common_kw,
    )
    ff_b = {
        str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
        for mk, vk in (sim_b.get("per_guide_equilibrium") or {}).items()
        if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
    }
    stage1_rows, _, _, _ = A.apply_correction_for_data_b(
        sim_b["expression_rows"],
        corr_r,
        data_a_map,
        matched_data_a=sim_a["matched_counts_by_gene"],
        corrected_virtual_mrna_a=float(sim_a["summary"]["correctedVirtualMrnaMolecules"]),
        repression_data_a=sim_a["repression_sums_by_gene"],
    )
    cf_a_state = sim_a.get("counterfactual_gene_state")
    cf_b_state = sim_b.get("counterfactual_gene_state")
    if tf_eta == 0.0 and (cf_a_state is not None or cf_b_state is not None):
        # `[P0-5]` Zero-allocation in-memory channel evaluation when `tf_eta == 0.0` (eliminates 157,360 45-key row dicts across 8 cube vertices)
        p_set = set(pert_members)
        sib_set = set(fam_members) - p_set
        cf_a_outer = cf_a_state or {}
        cf_b_outer = cf_b_state or {}
        bsub_outer = sim_a.get("baseline_subpop_calibration_by_gene") or {}
        eval_cf_fn = A.evaluate_gene_counterfactual_channels
        out_fast: dict[str, dict[str, float]] = {}
        for r in stage1_rows:
            gs = str(r.get("Gene_Symbol") or "").strip().upper()
            if co_expressed_set is not None and gs not in co_expressed_set:
                continue
            tpm_a = float(r.get("dataA_tpm") or 0.0)
            if not gs or tpm_a <= 0.0:
                continue
            raw_lfc = float(r["log2_fold_change"]) if isinstance(r.get("log2_fold_change"), (int, float)) else 0.0
            v_count = max(0, int(r.get("virtual_count") or 0))
            m_a = int(r.get("matched_molecules_dataA") or 0)
            sat_pct = round(100.0 * m_a / v_count, 2) if v_count > 0 else 0.0
            sa_v = max(1e-6, min(1.0, surv_a_map.get(gs, 1.0)))
            is_dir = gs in direct_genes
            if is_dir:
                pert_lfc, sib_lfc, other_lfc, nonlin_lfc, _ = eval_cf_fn(
                    cf_a_outer.get(gs),
                    cf_b_outer.get(gs),
                    raw_lfc,
                    p_set,
                    sib_set,
                    baseline_subpop_calibration_gene=bsub_outer.get(gs),
                    survival_formula=surv_formula,
                    overlap_mode=overlap_mode,
                    steric_gap_nt=gap_nt,
                    close_site_mode=close_mode,
                    return_recon_error=True,
                    fast_point_only=True,
                )
                pert_ch = round(pert_lfc, 8)
                sib_ch = round(sib_lfc, 8)
                oth_ch = round(other_lfc, 8)
                disp_ch = round(sib_lfc + other_lfc, 8)
                nonlin_ch = round(nonlin_lfc, 8)
            else:
                pert_ch = 0.0
                sib_ch = 0.0
                oth_ch = round(raw_lfc, 8)
                disp_ch = oth_ch
                nonlin_ch = 0.0
            y_cal, _hr_lfc, cal_chs = calibrate_gene_channels(
                raw_lfc,
                is_direct_target=is_dir,
                baseline_occupancy=sat_pct / 100.0,
                baseline_survival_a=sa_v,
                correction_r_fallback=float(r.get("correction_R") or 1.0),
                calibration_mode=amp_cal_mode,
                perturbed_mirna_log2fc=pert_ch,
                endogenous_displacement_log2fc=disp_ch,
                sibling_family_log2fc=sib_ch,
                other_mirnas_log2fc=oth_ch,
                nonlinear_interaction_log2fc=nonlin_ch,
                tf_cascade_log2fc=0.0,
                direct_gain=cal_direct_gain,
                indirect_gain=cal_indirect_gain,
                effective_stoichiometry_ratio=eff_stoich_cal,
            )
            d_ch = float(cal_chs["calibrated_perturbed_mirna_log2fc"])
            c_ch = (
                float(cal_chs["calibrated_sibling_family_log2fc"])
                + float(cal_chs["calibrated_other_mirnas_log2fc"])
                + float(cal_chs["calibrated_nonlinear_interaction_log2fc"])
            )
            out_fast[gs] = {"total": y_cal, "direct": d_ch, "competition": c_ch, "tpm": tpm_a}
        return out_fast, ff_a, ff_b

    rows_b, _, _, _, _, _ = A.enrich_perturbation_rows_and_recommendations(
        db_path,
        stage1_rows,
        baseline_tpm=baseline_rna,
        data_a=data_a_map,
        correction_r=corr_r,
        matched_data_a=sim_a["matched_counts_by_gene"],
        direct_target_genes=direct_genes,
        direction_of_perturbation=direction,
        tf_cascade_eta=tf_eta,
        repression_strength=rep_strength,
        tf_control_mode="normal",
        repression_by_gene_mirna_a=sim_a["repression_by_gene_mirna"],
        repression_by_gene_mirna_b=sim_b["repression_by_gene_mirna"],
        bound_ago2_by_mirna_a=sim_a.get("bound_ago2_by_gene_mirna"),
        bound_ago2_by_mirna_b=sim_b.get("bound_ago2_by_gene_mirna"),
        counterfactual_sites_a=sim_a.get("counterfactual_gene_state"),
        counterfactual_sites_b=sim_b.get("counterfactual_gene_state"),
        baseline_subpop_calibration_by_gene=sim_a.get("baseline_subpop_calibration_by_gene"),
        continuous_survival_formula=surv_formula,
        site_overlap_mode=overlap_mode,
        steric_exclusion_gap_nt=gap_nt,
        close_site_interaction_mode=close_mode,
        perturbed_members_set=set(pert_members),
        sibling_family_set=set(fam_members),
        conn=conn,
        fast_point_only=True,
    )
    out: dict[str, dict[str, float]] = {}
    for r in rows_b:
        gs = str(r.get("Gene_Symbol") or "").strip().upper()
        if co_expressed_set is not None and gs not in co_expressed_set:
            continue
        tpm_a = float(r.get("dataA_tpm") or 0.0)
        if not gs or tpm_a <= 0.0:
            continue
        raw_lfc = float(r["log2_fold_change"]) if isinstance(r.get("log2_fold_change"), (int, float)) else 0.0
        sa_v = max(1e-6, min(1.0, surv_a_map.get(gs, 1.0)))
        is_dir = gs in direct_genes
        pert_ch = float(r.get("perturbed_mirna_log2fc") or 0.0)
        disp_ch = float(r.get("endogenous_displacement_log2fc") or 0.0)
        tf_ch = float(r.get("tf_cascade_log2fc") or 0.0)
        y_cal, _hr_lfc, cal_chs = calibrate_gene_channels(
            raw_lfc,
            is_direct_target=is_dir,
            baseline_occupancy=float(r.get("baseline_saturation_pct") or 0.0) / 100.0,
            baseline_survival_a=sa_v,
            correction_r_fallback=float(r.get("correction_R") or 1.0),
            calibration_mode=amp_cal_mode,
            perturbed_mirna_log2fc=pert_ch,
            endogenous_displacement_log2fc=disp_ch,
            sibling_family_log2fc=float(r.get("sibling_family_log2fc") or 0.0),
            other_mirnas_log2fc=float(r.get("other_mirnas_log2fc") or 0.0),
            nonlinear_interaction_log2fc=float(r.get("nonlinear_interaction_log2fc") or 0.0),
            tf_cascade_log2fc=tf_ch,
            direct_gain=cal_direct_gain,
            indirect_gain=cal_indirect_gain,
            effective_stoichiometry_ratio=eff_stoich_cal,
        )
        d_ch = float(cal_chs["calibrated_perturbed_mirna_log2fc"])
        c_ch = (
            float(cal_chs["calibrated_sibling_family_log2fc"])
            + float(cal_chs["calibrated_other_mirnas_log2fc"])
            + float(cal_chs["calibrated_nonlinear_interaction_log2fc"])
        )
        out[gs] = {"total": y_cal, "direct": d_ch, "competition": c_ch, "tpm": tpm_a}
    return out, ff_a, ff_b


def _calibrate_nondirect_genes_vec(
    raw_lfc_arr: Any,
    surv_a_arr: Any,
    *,
    calibration_mode: str,
    indirect_gain: float,
    effective_stoichiometry_ratio: float | None = None,
    saturation_cap_log2fc: float = 3.2,
) -> Any:
    """Vectorized IEEE-754 exact equivalent of `calibrate_gene_channels(..., is_direct_target=False, tf_cascade_log2fc=0.0)`."""
    assert np is not None
    mode_norm = str(calibration_mode or "rate_space_kinetic_calibrated").strip().lower()
    if mode_norm in {"off", "none", "uncalibrated", "raw_biophysical"}:
        return np.array(raw_lfc_arr, dtype=np.float64, copy=True)

    stoich_mult = 1.0
    if mode_norm == "rate_space_kinetic_calibrated" and effective_stoichiometry_ratio is not None and float(effective_stoichiometry_ratio) > 0.0:
        stoich_mult = max(0.78, min(1.28, math.pow(float(effective_stoichiometry_ratio) / 0.048, 0.25)))
    eff_ind_gain = max(0.0, float(indirect_gain) * stoich_mult)

    s_a_clamped = np.clip(surv_a_arr, 1e-6, 1.0)
    h_raw = -np.log2(s_a_clamped)
    scaled = raw_lfc_arr * eff_ind_gain

    if mode_norm == "rate_space_kinetic_calibrated":
        g_ind_eff = max(1e-6, eff_ind_gain)
        h_ceil = np.log2(1.0 + g_ind_eff * (np.power(2.0, np.minimum(15.0, h_raw)) - 1.0))
        out = np.array(scaled, dtype=np.float64, copy=True)
        pos_mask = out > 0.0
        if np.any(pos_mask):
            rem_up = max(1e-6, float(saturation_cap_log2fc) - 1.2)
            hi_pos = pos_mask & (out > 1.2)
            if np.any(hi_pos):
                out[hi_pos] = 1.2 + rem_up * np.tanh((out[hi_pos] - 1.2) / rem_up)
            zero_ceil = pos_mask & (h_ceil <= 1e-12)
            if np.any(zero_ceil):
                out[zero_ceil] = 0.0
            knee = 0.85 * h_ceil
            over_knee = pos_mask & (h_ceil > 1e-12) & (out > knee)
            if np.any(over_knee):
                head = np.maximum(1e-9, h_ceil[over_knee] - knee[over_knee])
                out[over_knee] = np.minimum(h_ceil[over_knee], knee[over_knee] + head * np.tanh((out[over_knee] - knee[over_knee]) / head))
        neg_hi = (scaled <= 0.0) & (out < -1.2)
        if np.any(neg_hi):
            eff_sat_cap = min(float(saturation_cap_log2fc), 2.35)
            rem_dn = max(1e-6, eff_sat_cap - 1.2)
            out[neg_hi] = -(1.2 + rem_dn * np.tanh((np.abs(out[neg_hi]) - 1.2) / rem_dn))
        return out

    # Historical `nested_cv_calibrated` (`v1.25.2` trajectory)
    h_ceil_lin = eff_ind_gain * h_raw
    out_lin = np.array(scaled, dtype=np.float64, copy=True)
    rem_lin = max(1e-6, float(saturation_cap_log2fc) - 1.2)
    hi_abs = np.abs(out_lin) > 1.2
    if np.any(hi_abs):
        sgn = np.where(out_lin[hi_abs] >= 0.0, 1.0, -1.0)
        out_lin[hi_abs] = sgn * (1.2 + rem_lin * np.tanh((np.abs(out_lin[hi_abs]) - 1.2) / rem_lin))
    pos_l = out_lin > 0.0
    if np.any(pos_l):
        zero_cl = pos_l & (h_ceil_lin <= 1e-12)
        if np.any(zero_cl):
            out_lin[zero_cl] = 0.0
        knee_l = 0.85 * h_ceil_lin
        over_kl = pos_l & (h_ceil_lin > 1e-12) & (out_lin > knee_l)
        if np.any(over_kl):
            head_l = np.maximum(1e-9, h_ceil_lin[over_kl] - knee_l[over_kl])
            tap_l = knee_l[over_kl] + head_l * np.tanh((out_lin[over_kl] - knee_l[over_kl]) / head_l)
            raw_floor = np.minimum(h_ceil_lin[over_kl], np.maximum(0.0, raw_lfc_arr[over_kl]))
            out_lin[over_kl] = np.minimum(h_ceil_lin[over_kl], np.maximum(raw_floor, tap_l))
    return out_lin


def _eval_cube_vertex_worker(spec: dict[str, Any]) -> tuple[tuple[bool, bool, bool], dict[str, dict[str, float]]]:
    """Process-pool worker evaluating one `(b_m, b_t, b_r)` vertex of the `2^3` Shapley cube over read-only SQLite + shared mmap CSR (`P0-5`)."""
    from mirage_core import engine_core as A

    db_p = Path(spec["db_path"])
    with A._open_pinned_reference_snapshot(db_p) as (conn, _pb, _ph):
        precomp = A.build_mrna_profile_from_weights(
            spec["baseline_rna"], int(spec["max_mrna"]), seed=1, include_molecule_stream=False
        )
        c_out, _, _ = _eval_counterfactual_corner_in_memory(
            conn,
            db_p,
            profile_id=int(spec["profile_id"]),
            raw_mirna_weights=spec["raw_mirna_weights"],
            cal_mirna_weights=spec["cal_mirna_weights"],
            baseline_rna=spec["baseline_rna"],
            precomp_mrna=precomp,
            stoichiometry_ratio=float(spec["stoichiometry_ratio"]),
            perturbed_mirna=str(spec["perturbed_mirna"]),
            effect=str(spec["effect"]),
            tissue=str(spec["tissue"]),
            preset_opts=spec["preset_opts"],
            tf_cascade_mode=str(spec["tf_cascade_mode"]),
            precomputed_plan=spec["precomputed_plan"],
            precomputed_direct_genes=set(spec["precomputed_direct_genes"]),
            co_expressed_set=set(spec["co_expressed_set"]),
        )
    return tuple(spec["ck"]), c_out  # type: ignore[return-value]


def compare_cell_states(
    db_path: str | Path,
    *,
    state_a_name: str,
    state_b_name: str,
    rna_state_a: dict[str, float],
    rna_state_b: dict[str, float],
    mirna_state_a: dict[str, float] | str,
    mirna_state_b: dict[str, float] | str,
    perturbed_mirna: str,
    effect: str = "mimic_35pct",
    stoichiometry_ratio_a: float | None = None,
    stoichiometry_ratio_b: float | None = None,
    min_expressed_tpm: float = 1.0,
    sign_flip_min_margin: float = 0.10,
    preset: str = DEFAULT_CANONICAL_PRESET_ID,
    tissue: str = "liver",
    condition: str = "normal",
    tissue_a: str | None = None,
    tissue_b: str | None = None,
    condition_a: str | None = None,
    condition_b: str | None = None,
    tf_cascade_mode: str = "auto",
    mirna_evidence_tier: str = "measured_matched_small_rna",
) -> dict[str, Any]:
    """Run Exact `2^3 = 8` Shapley Competition Rewiring Decomposition between cell states `A` and `B` (`R-14`)."""
    from mirage_core import engine_core as A

    db_p = Path(db_path).resolve()
    p_opts = resolve_preset_options(preset)
    base_rho = float(p_opts.get("stoichiometryRatio", 0.048))
    eff_tis_a = str(tissue_a or tissue or "liver").strip()
    eff_tis_b = str(tissue_b or tissue or "liver").strip()
    eff_cond_a = str(condition_a or condition or "normal").strip()
    eff_cond_b = str(condition_b or condition or "normal").strip()
    stoich_mode = str(p_opts.get("stoichiometryMode") or "fixed_canonical").strip().lower()

    norm_rna_a = {str(k).strip().upper(): float(v) for k, v in rna_state_a.items() if str(k).strip()}
    norm_rna_b = {str(k).strip().upper(): float(v) for k, v in rna_state_b.items() if str(k).strip()}

    if stoichiometry_ratio_a is None or stoichiometry_ratio_b is None:
        if stoich_mode == "lineage_and_ago_mrna_calibrated":
            rho_lin_a, _ = resolve_effective_stoichiometry_ratio(
                base_rho, stoichiometry_mode=stoich_mode, tissue_code=eff_tis_a, baseline_tpm=norm_rna_a
            )
            rho_lin_b, _ = resolve_effective_stoichiometry_ratio(
                base_rho, stoichiometry_mode=stoich_mode, tissue_code=eff_tis_b, baseline_tpm=norm_rna_b
            )
            rho_a = float(stoichiometry_ratio_a if stoichiometry_ratio_a is not None else rho_lin_a)
            rho_b = float(stoichiometry_ratio_b if stoichiometry_ratio_b is not None else rho_lin_b)
        else:
            eb_rhos = compute_empirical_bayes_ago2_stoichiometry(
                {state_a_name: norm_rna_a, state_b_name: norm_rna_b},
                base_stoichiometry_ratio=base_rho,
            )
            rho_a = float(stoichiometry_ratio_a if stoichiometry_ratio_a is not None else eb_rhos[state_a_name])
            rho_b = float(stoichiometry_ratio_b if stoichiometry_ratio_b is not None else eb_rhos[state_b_name])
    else:
        rho_a = float(stoichiometry_ratio_a)
        rho_b = float(stoichiometry_ratio_b)

    all_genes = sorted(set(norm_rna_a) | set(norm_rna_b))
    co_expressed: list[str] = []
    lineage_restricted: list[dict[str, Any]] = []
    tau = max(1e-6, float(min_expressed_tpm))
    for g in all_genes:
        ta = norm_rna_a.get(g, 0.0)
        tb = norm_rna_b.get(g, 0.0)
        if ta >= tau and tb >= tau:
            co_expressed.append(g)
        elif ta >= tau or tb >= tau:
            lineage_restricted.append(
                {
                    "geneSymbol": g,
                    "expressedInState": state_a_name if ta >= tau else state_b_name,
                    "tpmStateA": round(ta, 4),
                    "tpmStateB": round(tb, 4),
                    "exclusionReason": "lineage_restricted_expression",
                }
            )

    max_mrna_p = int(p_opts.get("maxMrnaMolecules", 250_000))
    loading_mode_p = str(p_opts.get("ago2LoadingMode") or "calibrated")
    cube_cache: dict[tuple[bool, bool, bool], dict[str, dict[str, float]]] = {}
    cube_ff_cache: dict[tuple[bool, bool, bool], dict[str, float]] = {}
    cube_ff_b_cache: dict[tuple[bool, bool, bool], dict[str, float]] = {}
    corners: dict[int, dict[str, dict[str, float]]] = {}
    co_expressed_set = set(co_expressed)

    with A._open_pinned_reference_snapshot(db_p) as (conn, _pinned_bundle, _pinned_hash):
        pid_a = _resolve_profile_id_fast(conn, eff_tis_a, eff_cond_a)
        pid_b = _resolve_profile_id_fast(conn, eff_tis_b, eff_cond_b)
        raw_mir_a, cal_mir_a = _normalize_mirna_input_in_memory(conn, mirna_state_a, loading_mode_p)
        raw_mir_b, cal_mir_b = _normalize_mirna_input_in_memory(conn, mirna_state_b, loading_mode_p)
        precomp_a = A.build_mrna_profile_from_weights(norm_rna_a, max_mrna_p, seed=1, include_molecule_stream=False)
        precomp_b = A.build_mrna_profile_from_weights(norm_rna_b, max_mrna_p, seed=1, include_molecule_stream=False)

        same_m = raw_mir_a == raw_mir_b and cal_mir_a == cal_mir_b
        same_t = norm_rna_a == norm_rna_b and eff_tis_a == eff_tis_b and eff_cond_a == eff_cond_b
        same_r = abs(rho_a - rho_b) <= 1e-12

        # `[P0-5]` Hoist perturbation plan & direct-target SQL query outside the 8-vertex cube loop (1x instead of 8x!)
        preset_obj_sh = A.PERTURBATION_PRESETS[effect]
        plan_a_sh = A.resolve_perturbation_plan_and_weights(
            conn,
            raw_mirna=perturbed_mirna,
            preset=preset_obj_sh,
            perturb_family=False,
            raw_locus_id=None,
            parsed_locus_share=None,
            base_weights=cal_mir_a,
            raw_base_weights=raw_mir_a,
            ago2_loading_mode=loading_mode_p,
        )
        plan_b_sh = (
            plan_a_sh
            if same_m
            else A.resolve_perturbation_plan_and_weights(
                conn,
                raw_mirna=perturbed_mirna,
                preset=preset_obj_sh,
                perturb_family=False,
                raw_locus_id=None,
                parsed_locus_share=None,
                base_weights=cal_mir_b,
                raw_base_weights=raw_mir_b,
                ago2_loading_mode=loading_mode_p,
            )
        )
        pert_members_sh = list(plan_a_sh.get("perturbed_members") or [plan_a_sh["canonical"]])
        direct_fams_sh = {fk for pm in pert_members_sh for fk in A.target_families_for_mirna(conn, pm)}
        direct_genes_sh: set[str] = set()
        if direct_fams_sh:
            ph_sh = ",".join("?" for _ in direct_fams_sh)
            for (gs_sh,) in conn.execute(
                f"SELECT DISTINCT gene_symbol FROM target_prediction WHERE targetscan_family IN ({ph_sh})",
                tuple(direct_fams_sh),
            ):
                direct_genes_sh.add(str(gs_sh))

        distinct_cks: list[tuple[bool, bool, bool]] = []
        for mask in range(8):
            b_m = bool(mask & 1) and not same_m
            b_t = bool(mask & 2) and not same_t
            b_r = bool(mask & 4) and not same_r
            ck = (b_m, b_t, b_r)
            if ck not in distinct_cks:
                distinct_cks.append(ck)

        # `[P2-2]` Avoid ephemeral per-call `spawn` ProcessPoolExecutor (~2.6s Python + module import + 8x pickle tax)
        # by default; run in-process with precomputed mRNA profiles, hot CSR `mmap`, and 3-bit Gray-code homotopy warm-starts
        # (`~1.2-1.6s`, `-1.7 GiB` RAM), while retaining optional multiprocess mode via `MIRAGE_SHAPLEY_SPAWN_POOL=1`.
        use_parallel_cube = bool(
            os.environ.get("MIRAGE_SHAPLEY_SPAWN_POOL") == "1"
            and len(distinct_cks) >= 4
            and len(co_expressed_set) >= 1000
            and not mp.current_process().daemon
            and (os.cpu_count() or 1) >= 2
        )
        if use_parallel_cube:
            n_w = min(len(distinct_cks), min(8, max(2, os.cpu_count() or 4)))
            worker_specs = [
                {
                    "ck": ck,
                    "db_path": str(db_p),
                    "max_mrna": max_mrna_p,
                    "profile_id": (pid_b if ck[1] else pid_a),
                    "raw_mirna_weights": (raw_mir_b if ck[0] else raw_mir_a),
                    "cal_mirna_weights": (cal_mir_b if ck[0] else cal_mir_a),
                    "baseline_rna": (norm_rna_b if ck[1] else norm_rna_a),
                    "stoichiometry_ratio": (rho_b if ck[2] else rho_a),
                    "perturbed_mirna": perturbed_mirna,
                    "effect": effect,
                    "tissue": (eff_tis_b if ck[1] else eff_tis_a),
                    "preset_opts": p_opts,
                    "tf_cascade_mode": tf_cascade_mode,
                    "precomputed_plan": (plan_b_sh if ck[0] else plan_a_sh),
                    "precomputed_direct_genes": sorted(direct_genes_sh),
                    "co_expressed_set": co_expressed,
                }
                for ck in distinct_cks
            ]
            with ProcessPoolExecutor(max_workers=n_w, mp_context=mp.get_context("spawn")) as pool:
                for ck_done, c_out_done in pool.map(_eval_cube_vertex_worker, worker_specs):
                    cube_cache[ck_done] = c_out_done
            for mask in range(8):
                b_m = bool(mask & 1) and not same_m
                b_t = bool(mask & 2) and not same_t
                b_r = bool(mask & 4) and not same_r
                corners[mask] = cube_cache[(b_m, b_t, b_r)]
            v_tot_8 = None
            v_dir_8 = None
            v_cmp_8 = None
            valid_coexp_mask = None
        else:
            _, tf_eta_sh = A.parse_tf_cascade_eta(tf_cascade_mode, float(preset_obj_sh.get("default_eta", 0.0)))
            matching_mode_sh = str(p_opts.get("matchingMode") or "continuous_langmuir")
            surv_formula_sh = str(p_opts.get("continuousSurvivalFormula", "coupled_steady_state_kinetic"))
            overlap_mode_sh = str(p_opts.get("siteOverlapMode", "competitive"))
            use_two_snapshot_fast = bool(
                HAS_NUMPY
                and getattr(A, "HAS_NUMPY", True)
                and np is not None
                and os.environ.get("MIRAGE_SHAPLEY_LEGACY_CORNER") != "1"
                and tf_eta_sh == 0.0
                and surv_formula_sh == "coupled_steady_state_kinetic"
                and overlap_mode_sh == "competitive"
                and matching_mode_sh in {"continuous_langmuir", "loading_competition_only", "target_depletion_only", "no_competition"}
            )
            compiled_solvers_by_bt: dict[bool, dict[str, Any] | None] = {}
            if use_two_snapshot_fast:
                var_a_sh = dict(plan_a_sh["variant_weights"])
                var_b_sh = dict(plan_b_sh["variant_weights"])
                superset_mirna: dict[str, float] = {}
                for d_sup in (cal_mir_a, cal_mir_b, var_a_sh, var_b_sh):
                    for mk_s, wv_s in d_sup.items():
                        fv_s = float(wv_s)
                        if fv_s > superset_mirna.get(mk_s, 0.0):
                            superset_mirna[mk_s] = fv_s
                active_frac_sh = float(p_opts.get("activeMirnaFraction", 0.85))
                rep_strength_sh = float(p_opts.get("repressionStrength", 0.8))
                rep_mode_sh = str(p_opts.get("repressionMode", "cooperative"))
                rank_beta_sh = float(p_opts.get("rankCouplingBeta", 1.5))
                pool_mode_sh = str(p_opts.get("ago2PoolMode", "proportional"))
                close_mode_sh = str(p_opts.get("closeSiteInteractionMode", "boltzmann_cooperative_13nt"))
                gap_nt_sh = int(p_opts.get("stericExclusionGapNt", 7))
                bg_sink_sh = float(p_opts.get("unindexedGuideBackgroundSinkCapacity", 0.35))
                apo_turn_sh = float(p_opts.get("apoAgo2TurnoverRatio", 2.5))
                cds_decoy_sh = float(p_opts.get("cdsDecoyDemandFraction", 0.30))
                sponge_frac_sh = float(p_opts.get("nonconservedSeedSpongeFraction", 0.25))
                post_eff_sh = str(p_opts.get("postBindingEfficacyMode", "pure_context_orthogonal"))
                loc_acc_sh = str(p_opts.get("localAccessibilityMode", "off"))
                cds_sp_ov_sh = str(p_opts.get("cdsSpongeOverlapMode", "non_overlapping_r07"))
                amp_cal_sh = str(p_opts.get("amplitudeCalibrationMode", "rate_space_kinetic_calibrated"))
                cal_dg_sh = float(p_opts.get("calibrationDirectGain", CALIBRATED_DEGRADATION_GAIN))
                cal_ig_sh = float(p_opts.get("calibrationIndirectGain", CALIBRATED_INDIRECT_GAIN))
                stoich_m_sh = str(p_opts.get("stoichiometryMode") or "fixed_canonical").strip().lower()

                needed_bts = sorted({ck_i[1] for ck_i in distinct_cks})
                for bt_flag in needed_bts:
                    compiled_solvers_by_bt[bt_flag] = A.compile_coupled_transcriptome_solver(
                        conn,
                        profile_id=(pid_b if bt_flag else pid_a),
                        mirna_weights_superset=superset_mirna,
                        matching_mode=matching_mode_sh,
                        max_mrna_molecules=max_mrna_p,
                        active_mirna_fraction=active_frac_sh,
                        repression_strength=rep_strength_sh,
                        repression_mode=rep_mode_sh,
                        rank_coupling_beta=rank_beta_sh,
                        ago2_pool_mode=pool_mode_sh,
                        seed=1,
                        baseline_tpm=(norm_rna_b if bt_flag else norm_rna_a),
                        raw_mirna_weights=(raw_mir_b if bt_flag else raw_mir_a),
                        continuous_survival_formula=surv_formula_sh,
                        close_site_interaction_mode=close_mode_sh,
                        steric_exclusion_gap_nt=gap_nt_sh,
                        unindexed_guide_background_sink=bg_sink_sh,
                        site_overlap_mode=overlap_mode_sh,
                        post_binding_efficacy_mode=post_eff_sh,
                        apo_ago2_turnover_ratio=apo_turn_sh,
                        cds_decoy_demand_fraction=cds_decoy_sh,
                        nonconserved_seed_sponge_fraction=sponge_frac_sh,
                        precomputed_mrna_profile_and_ranks=(precomp_b if bt_flag else precomp_a),
                        tissue_code=(eff_tis_b if bt_flag else eff_tis_a),
                        local_accessibility_mode=loc_acc_sh,
                        cds_sponge_overlap_mode=cds_sp_ov_sh,
                    )
                if any(v_cs is None for v_cs in compiled_solvers_by_bt.values()):
                    use_two_snapshot_fast = False

            if use_two_snapshot_fast and np is not None:
                cf_direct_coexp = direct_genes_sh & co_expressed_set
                p_set_a = set(plan_a_sh.get("perturbed_members") or [plan_a_sh["canonical"]])
                sib_set_a = set(plan_a_sh.get("family_members") or p_set_a) - p_set_a
                p_set_b = set(plan_b_sh.get("perturbed_members") or [plan_b_sh["canonical"]])
                sib_set_b = set(plan_b_sh.get("family_members") or p_set_b) - p_set_b
                base_w_sum_a = math.fsum(max(0.0, float(v)) for v in cal_mir_a.values())
                base_w_sum_b = math.fsum(max(0.0, float(v)) for v in cal_mir_b.values())
                eval_cf_fn = A.evaluate_gene_counterfactual_channels

                n_coexp = len(co_expressed)
                coexp_g2pos = {g: idx_c for idx_c, g in enumerate(co_expressed)}
                ck_to_slot = {ck_i: idx_k for idx_k, ck_i in enumerate(distinct_cks)}
                n_cks = len(distinct_cks)
                ck_tot_mat = np.zeros((n_cks, n_coexp), dtype=np.float64)
                ck_dir_mat = np.zeros((n_cks, n_coexp), dtype=np.float64)
                ck_cmp_mat = np.zeros((n_cks, n_coexp), dtype=np.float64)
                ck_pos_mask = np.zeros((n_cks, n_coexp), dtype=bool)

                warm_a_by_ck: dict[tuple[bool, bool, bool], list[float]] = {}
                warm_b_by_ck: dict[tuple[bool, bool, bool], tuple[list[float], Any]] = {}

                for bt_flag in sorted({ck_i[1] for ck_i in distinct_cks}):
                    c_solver = compiled_solvers_by_bt[bt_flag]
                    assert c_solver is not None
                    s_g2i: dict[str, int] = c_solver["g2i"]
                    coexp_present = [g for g in co_expressed if g in s_g2i]
                    nondir_genes = [g for g in coexp_present if g not in cf_direct_coexp]
                    dir_genes = [g for g in coexp_present if g in cf_direct_coexp]
                    nondir_idx_np = np.asarray([s_g2i[g] for g in nondir_genes], dtype=np.intp)
                    nondir_cpos_np = np.asarray([coexp_g2pos[g] for g in nondir_genes], dtype=np.intp)

                    bt_cks = [ck_i for ck_i in distinct_cks if ck_i[1] == bt_flag]
                    for ck in bt_cks:
                        k_slot = ck_to_slot[ck]
                        b_m, b_t, b_r = ck
                        eff_rho_ck = max(1e-4, float(rho_b if b_r else rho_a))
                        max_mirna_ck = max(100, int(round(max_mrna_p * eff_rho_ck)))
                        cal_mir_ck = cal_mir_b if b_m else cal_mir_a
                        plan_ck = plan_b_sh if b_m else plan_a_sh
                        base_w_ck = base_w_sum_b if b_m else base_w_sum_a
                        p_set_ck = p_set_b if b_m else p_set_a
                        sib_set_ck = sib_set_b if b_m else sib_set_a
                        eff_stoich_ck = eff_rho_ck if stoich_m_sh not in {"fixed_canonical", "fixed", "canonical", "off"} else None

                        warm_a_rec = (
                            warm_a_by_ck.get((b_m, b_t, False))
                            or warm_a_by_ck.get((False, b_t, b_r))
                            or warm_a_by_ck.get((False, b_t, False))
                        )
                        st_a = c_solver["solve_baseline_state"](
                            cal_mir_ck,
                            max_mirna_molecules=max_mirna_ck,
                            base_mirna_weight_sum=base_w_ck,
                            warm_f_free_by_rec=warm_a_rec,
                            cf_gene_set=cf_direct_coexp,
                        )
                        warm_a_by_ck[ck] = st_a["f_free_by_rec"]

                        warm_b_tup = (
                            warm_b_by_ck.get((b_m, b_t, False))
                            or warm_b_by_ck.get((False, b_t, b_r))
                            or warm_b_by_ck.get((False, b_t, False))
                        )
                        st_b = c_solver["solve_perturbed_state"](
                            dict(plan_ck["variant_weights"]),
                            max_mirna_molecules=max_mirna_ck,
                            base_mirna_weight_sum=base_w_ck,
                            baseline_state=st_a,
                            target_accessible_fractions=plan_ck.get("target_accessible_fractions"),
                            warm_f_free_by_rec=(warm_b_tup[0] if warm_b_tup is not None else None),
                            warm_m_var=(warm_b_tup[1] if warm_b_tup is not None else None),
                            cf_gene_set=cf_direct_coexp,
                        )
                        warm_b_by_ck[ck] = (st_b["f_free_by_rec"], st_b["m_var_cur"])

                        raw_lfc_np = st_b["raw_lfc_np"]
                        surv_fac_a_np = st_a["surv_factor_a_np"]
                        data_a_np = st_a["data_a_np"]
                        corr_r_np = st_a["corr_r_np"]

                        if len(nondir_genes) > 0:
                            nd_tpm_np = data_a_np[nondir_idx_np]
                            nd_pos = nd_tpm_np > 0.0
                            nd_cal_np = _calibrate_nondirect_genes_vec(
                                raw_lfc_np[nondir_idx_np],
                                surv_fac_a_np[nondir_idx_np],
                                calibration_mode=amp_cal_sh,
                                indirect_gain=cal_ig_sh,
                                effective_stoichiometry_ratio=eff_stoich_ck,
                            )
                            pos_cpos = nondir_cpos_np[nd_pos]
                            pos_cal = nd_cal_np[nd_pos]
                            ck_tot_mat[k_slot, pos_cpos] = pos_cal
                            ck_cmp_mat[k_slot, pos_cpos] = pos_cal
                            ck_pos_mask[k_slot, pos_cpos] = True

                        cf_a_map = st_a["cf_sites_a"]
                        cf_b_map = st_b["cf_sites_b"]
                        bsub_map = st_a["cal_by_gene_direct"]
                        for gs_d in dir_genes:
                            gi_d = s_g2i[gs_d]
                            tpm_d = float(data_a_np[gi_d])
                            if tpm_d <= 0.0:
                                continue
                            raw_d = float(raw_lfc_np[gi_d])
                            sa_d = max(1e-6, min(1.0, float(surv_fac_a_np[gi_d])))
                            pert_lfc, sib_lfc, other_lfc, nonlin_lfc, _ = eval_cf_fn(
                                cf_a_map.get(gs_d),
                                cf_b_map.get(gs_d),
                                raw_d,
                                p_set_ck,
                                sib_set_ck,
                                baseline_subpop_calibration_gene=bsub_map.get(gs_d),
                                survival_formula=surv_formula_sh,
                                overlap_mode=overlap_mode_sh,
                                steric_gap_nt=gap_nt_sh,
                                close_site_mode=close_mode_sh,
                                return_recon_error=True,
                                fast_point_only=True,
                            )
                            pert_ch = round(pert_lfc, 8)
                            sib_ch = round(sib_lfc, 8)
                            oth_ch = round(other_lfc, 8)
                            disp_ch = round(sib_lfc + other_lfc, 8)
                            nonlin_ch = round(nonlin_lfc, 8)
                            y_cal_d, _hr_d, cal_chs_d = calibrate_gene_channels(
                                raw_d,
                                is_direct_target=True,
                                baseline_occupancy=0.0,
                                baseline_survival_a=sa_d,
                                correction_r_fallback=float(corr_r_np[gi_d]),
                                calibration_mode=amp_cal_sh,
                                perturbed_mirna_log2fc=pert_ch,
                                endogenous_displacement_log2fc=disp_ch,
                                sibling_family_log2fc=sib_ch,
                                other_mirnas_log2fc=oth_ch,
                                nonlinear_interaction_log2fc=nonlin_ch,
                                tf_cascade_log2fc=0.0,
                                direct_gain=cal_dg_sh,
                                indirect_gain=cal_ig_sh,
                                effective_stoichiometry_ratio=eff_stoich_ck,
                            )
                            d_ch_v = float(cal_chs_d["calibrated_perturbed_mirna_log2fc"])
                            c_ch_v = (
                                float(cal_chs_d["calibrated_sibling_family_log2fc"])
                                + float(cal_chs_d["calibrated_other_mirnas_log2fc"])
                                + float(cal_chs_d["calibrated_nonlinear_interaction_log2fc"])
                            )
                            cpos_d = coexp_g2pos[gs_d]
                            ck_tot_mat[k_slot, cpos_d] = y_cal_d
                            ck_dir_mat[k_slot, cpos_d] = d_ch_v
                            ck_cmp_mat[k_slot, cpos_d] = c_ch_v
                            ck_pos_mask[k_slot, cpos_d] = True
                        cube_cache[ck] = {}

                mask_slots = [
                    ck_to_slot[(bool(m & 1) and not same_m, bool(m & 2) and not same_t, bool(m & 4) and not same_r)]
                    for m in range(8)
                ]
                v_tot_8 = ck_tot_mat[mask_slots]
                v_dir_8 = ck_dir_mat[mask_slots]
                v_cmp_8 = ck_cmp_mat[mask_slots]
                valid_coexp_mask = ck_pos_mask[mask_slots[0]] & ck_pos_mask[mask_slots[7]]
            else:
                v_tot_8 = None
                v_dir_8 = None
                v_cmp_8 = None
                valid_coexp_mask = None
                for mask in range(8):
                    b_m = bool(mask & 1) and not same_m
                    b_t = bool(mask & 2) and not same_t
                    b_r = bool(mask & 4) and not same_r
                    ck = (b_m, b_t, b_r)
                    if ck not in cube_cache:
                        # Dual homotopy warm-start along adjacent cube edges (`P0-5`)
                        warm_ff_ck = (
                            cube_ff_cache.get((b_m, b_t, False))
                            or cube_ff_cache.get((b_m, False, b_r))
                            or cube_ff_cache.get((False, b_t, b_r))
                            or cube_ff_cache.get((False, False, False))
                        )
                        warm_ff_b_ck = (
                            cube_ff_b_cache.get((b_m, b_t, False))
                            or cube_ff_b_cache.get((b_m, False, b_r))
                            or cube_ff_b_cache.get((False, b_t, b_r))
                            or cube_ff_b_cache.get((False, False, False))
                        )
                        c_out, c_ff, c_ff_b = _eval_counterfactual_corner_in_memory(
                            conn,
                            db_p,
                            profile_id=(pid_b if b_t else pid_a),
                            raw_mirna_weights=(raw_mir_b if b_m else raw_mir_a),
                            cal_mirna_weights=(cal_mir_b if b_m else cal_mir_a),
                            baseline_rna=(norm_rna_b if b_t else norm_rna_a),
                            precomp_mrna=(precomp_b if b_t else precomp_a),
                            stoichiometry_ratio=(rho_b if b_r else rho_a),
                            perturbed_mirna=perturbed_mirna,
                            effect=effect,
                            tissue=(eff_tis_b if b_t else eff_tis_a),
                            preset_opts=p_opts,
                            tf_cascade_mode=tf_cascade_mode,
                            initial_f_free_a=warm_ff_ck,
                            initial_f_free_b=warm_ff_b_ck,
                            precomputed_plan=(plan_b_sh if b_m else plan_a_sh),
                            precomputed_direct_genes=direct_genes_sh,
                            co_expressed_set=co_expressed_set,
                        )
                        cube_cache[ck] = c_out
                        if c_ff:
                            cube_ff_cache[ck] = c_ff
                        if c_ff_b:
                            cube_ff_b_cache[ck] = c_ff_b
                    corners[mask] = cube_cache[ck]

    # Exact 3-player Shapley weights: `|S|!(2 - |S|)! / 6`: `|S|=0 -> 1/3`, `|S|=1 -> 1/6`, `|S|=2 -> 1/3`
    def _shapley_3(vals8: list[float]) -> tuple[float, float, float, float, float, float]:
        phis = [0.0, 0.0, 0.0]
        for i_bit in range(3):
            bit_v = 1 << i_bit
            acc = 0.0
            for s_mask in range(8):
                if s_mask & bit_v:
                    continue
                sz = (s_mask & 1) + ((s_mask >> 1) & 1) + ((s_mask >> 2) & 1)
                w_s = (1.0 / 3.0) if sz in (0, 2) else (1.0 / 6.0)
                acc += w_s * (vals8[s_mask | bit_v] - vals8[s_mask])
            phis[i_bit] = acc
        # Pairwise Grabisch-Roubens Shapley interaction indices `I(i, j)`
        def _inter(b1: int, b2: int, b3: int) -> float:
            d0 = vals8[b1 | b2] - vals8[b1] - vals8[b2] + vals8[0]
            d1 = vals8[b1 | b2 | b3] - vals8[b1 | b3] - vals8[b2 | b3] + vals8[b3]
            return 0.5 * (d0 + d1)

        return phis[0], phis[1], phis[2], _inter(1, 2, 4), _inter(1, 4, 2), _inter(2, 4, 1)

    gene_decompositions: list[dict[str, Any]] = []
    ternary_coords: list[dict[str, Any]] = []
    max_add_res = 0.0
    delta_min = max(0.02, float(sign_flip_min_margin))

    if v_tot_8 is not None and v_dir_8 is not None and v_cmp_8 is not None and valid_coexp_mask is not None and np is not None:
        w0, w1 = 1.0 / 3.0, 1.0 / 6.0
        phi_m_arr = (
            w0 * (v_tot_8[1] - v_tot_8[0])
            + w1 * (v_tot_8[3] - v_tot_8[2])
            + w1 * (v_tot_8[5] - v_tot_8[4])
            + w0 * (v_tot_8[7] - v_tot_8[6])
        )
        phi_t_arr = (
            w0 * (v_tot_8[2] - v_tot_8[0])
            + w1 * (v_tot_8[3] - v_tot_8[1])
            + w1 * (v_tot_8[6] - v_tot_8[4])
            + w0 * (v_tot_8[7] - v_tot_8[5])
        )
        phi_r_arr = (
            w0 * (v_tot_8[4] - v_tot_8[0])
            + w1 * (v_tot_8[5] - v_tot_8[1])
            + w1 * (v_tot_8[6] - v_tot_8[2])
            + w0 * (v_tot_8[7] - v_tot_8[3])
        )
        phi_mc_arr = (
            w0 * (v_cmp_8[1] - v_cmp_8[0])
            + w1 * (v_cmp_8[3] - v_cmp_8[2])
            + w1 * (v_cmp_8[5] - v_cmp_8[4])
            + w0 * (v_cmp_8[7] - v_cmp_8[6])
        )
        phi_tc_arr = (
            w0 * (v_cmp_8[2] - v_cmp_8[0])
            + w1 * (v_cmp_8[3] - v_cmp_8[1])
            + w1 * (v_cmp_8[6] - v_cmp_8[4])
            + w0 * (v_cmp_8[7] - v_cmp_8[5])
        )
        phi_rc_arr = (
            w0 * (v_cmp_8[4] - v_cmp_8[0])
            + w1 * (v_cmp_8[5] - v_cmp_8[1])
            + w1 * (v_cmp_8[6] - v_cmp_8[2])
            + w0 * (v_cmp_8[7] - v_cmp_8[3])
        )
        i_mt_arr = 0.5 * ((v_tot_8[3] - v_tot_8[1] - v_tot_8[2] + v_tot_8[0]) + (v_tot_8[7] - v_tot_8[5] - v_tot_8[6] + v_tot_8[4]))
        i_mr_arr = 0.5 * ((v_tot_8[5] - v_tot_8[1] - v_tot_8[4] + v_tot_8[0]) + (v_tot_8[7] - v_tot_8[3] - v_tot_8[6] + v_tot_8[2]))
        i_tr_arr = 0.5 * ((v_tot_8[6] - v_tot_8[2] - v_tot_8[4] + v_tot_8[0]) + (v_tot_8[7] - v_tot_8[3] - v_tot_8[5] + v_tot_8[1]))
        ya_l = v_tot_8[0].tolist()
        yb_l = v_tot_8[7].tolist()
        vd0_l, vd7_l = v_dir_8[0].tolist(), v_dir_8[7].tolist()
        vc0_l, vc7_l = v_cmp_8[0].tolist(), v_cmp_8[7].tolist()
        pm_l, pt_l, pr_l = phi_m_arr.tolist(), phi_t_arr.tolist(), phi_r_arr.tolist()
        pmc_l, ptc_l, prc_l = phi_mc_arr.tolist(), phi_tc_arr.tolist(), phi_rc_arr.tolist()
        imt_l, imr_l, itr_l = i_mt_arr.tolist(), i_mr_arr.tolist(), i_tr_arr.tolist()
        val_l = valid_coexp_mask.tolist()

        for c_idx, g in enumerate(co_expressed):
            if not val_l[c_idx]:
                continue
            ya, yb = ya_l[c_idx], yb_l[c_idx]
            ddy = yb - ya
            phi_m, phi_t, phi_r = pm_l[c_idx], pt_l[c_idx], pr_l[c_idx]
            phi_m_c, phi_t_c, phi_r_c = pmc_l[c_idx], ptc_l[c_idx], prc_l[c_idx]
            i_mt, i_mr, i_tr = imt_l[c_idx], imr_l[c_idx], itr_l[c_idx]
            add_res = abs(ddy - (phi_m + phi_t + phi_r))
            if add_res > max_add_res:
                max_add_res = add_res
            abs_sum = abs(phi_m) + abs(phi_t) + abs(phi_r)
            if abs_sum > 1e-12:
                wm, wt, wr = abs(phi_m) / abs_sum, abs(phi_t) / abs_sum, abs(phi_r) / abs_sum
            else:
                wm, wt, wr = 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0
            sign_inv = bool(ya * yb < 0.0 and min(abs(ya), abs(yb)) >= delta_min)
            sim_margin = min(abs(ya), abs(yb)) if sign_inv else 0.0
            tug_of_war = bool(
                sign_inv
                and ((vd0_l[c_idx] < -0.05 and vc7_l[c_idx] > abs(vd7_l[c_idx])) or (vd7_l[c_idx] < -0.05 and vc0_l[c_idx] > abs(vd0_l[c_idx])))
            )
            max_inter = max(abs(i_mt), abs(i_mr), abs(i_tr))
            if abs(ddy) > 0.05 and max_inter / max(1e-9, abs(ddy)) >= 0.35:
                rewire_cls = "nonlinear_synergy_transition"
            elif wm >= wt and wm >= wr:
                rewire_cls = "guide_composition_driven"
            elif wt >= wm and wt >= wr:
                rewire_cls = "mrna_sponge_pool_driven"
            else:
                rewire_cls = "stoichiometry_driven"
            rec_g = {
                "geneSymbol": g,
                "log2FCStateA": round(ya, 6),
                "log2FCStateB": round(yb, 6),
                "deltaDeltaLog2FC": round(ddy, 6),
                "shapleyMirnomeM": round(phi_m, 6),
                "shapleyTranscriptomePoolT": round(phi_t, 6),
                "shapleyStoichiometryR": round(phi_r, 6),
                "shapleyCompetitionChannelM": round(phi_m_c, 6),
                "shapleyCompetitionChannelT": round(phi_t_c, 6),
                "shapleyCompetitionChannelR": round(phi_r_c, 6),
                "interactionMT": round(i_mt, 6),
                "interactionMR": round(i_mr, 6),
                "interactionTR": round(i_tr, 6),
                "barycentricShares": {"M": round(wm, 5), "T": round(wt, 5), "R": round(wr, 5)},
                "signInversion": sign_inv,
                "tugOfWarDirectVsCompetitionFlip": tug_of_war,
                "signInversionMarginLog2FC": round(sim_margin, 6),
                "rewiringMechanismClass": rewire_cls,
            }
            gene_decompositions.append(rec_g)
            if abs(ddy) >= 0.15 or sign_inv:
                ternary_coords.append(
                    {
                        "geneSymbol": g,
                        "wMirnomeM": round(wm, 5),
                        "wSpongePoolT": round(wt, 5),
                        "wStoichiometryR": round(wr, 5),
                        "absDeltaDeltaLog2FC": round(abs(ddy), 5),
                        "signInversion": sign_inv,
                        "rewiringMechanismClass": rewire_cls,
                    }
                )
    else:
        for g in co_expressed:
            if g not in corners[0] or g not in corners[7]:
                continue
            v_tot = [corners[m].get(g, {}).get("total", 0.0) for m in range(8)]
            v_dir = [corners[m].get(g, {}).get("direct", 0.0) for m in range(8)]
            v_cmp = [corners[m].get(g, {}).get("competition", 0.0) for m in range(8)]

            ya, yb = v_tot[0], v_tot[7]
            ddy = yb - ya
            phi_m, phi_t, phi_r, i_mt, i_mr, i_tr = _shapley_3(v_tot)
            phi_m_c, phi_t_c, phi_r_c, _, _, _ = _shapley_3(v_cmp)
            add_res = abs(ddy - (phi_m + phi_t + phi_r))
            if add_res > max_add_res:
                max_add_res = add_res

            abs_sum = abs(phi_m) + abs(phi_t) + abs(phi_r)
            if abs_sum > 1e-12:
                wm, wt, wr = abs(phi_m) / abs_sum, abs(phi_t) / abs_sum, abs(phi_r) / abs_sum
            else:
                wm, wt, wr = 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0

            sign_inv = bool(ya * yb < 0.0 and min(abs(ya), abs(yb)) >= delta_min)
            sim_margin = min(abs(ya), abs(yb)) if sign_inv else 0.0
            tug_of_war = bool(
                sign_inv
                and ((v_dir[0] < -0.05 and v_cmp[7] > abs(v_dir[7])) or (v_dir[7] < -0.05 and v_cmp[0] > abs(v_dir[0])))
            )
            max_inter = max(abs(i_mt), abs(i_mr), abs(i_tr))
            if abs(ddy) > 0.05 and max_inter / max(1e-9, abs(ddy)) >= 0.35:
                rewire_cls = "nonlinear_synergy_transition"
            elif wm >= wt and wm >= wr:
                rewire_cls = "guide_composition_driven"
            elif wt >= wm and wt >= wr:
                rewire_cls = "mrna_sponge_pool_driven"
            else:
                rewire_cls = "stoichiometry_driven"

            rec_g = {
                "geneSymbol": g,
                "log2FCStateA": round(ya, 6),
                "log2FCStateB": round(yb, 6),
                "deltaDeltaLog2FC": round(ddy, 6),
                "shapleyMirnomeM": round(phi_m, 6),
                "shapleyTranscriptomePoolT": round(phi_t, 6),
                "shapleyStoichiometryR": round(phi_r, 6),
                "shapleyCompetitionChannelM": round(phi_m_c, 6),
                "shapleyCompetitionChannelT": round(phi_t_c, 6),
                "shapleyCompetitionChannelR": round(phi_r_c, 6),
                "interactionMT": round(i_mt, 6),
                "interactionMR": round(i_mr, 6),
                "interactionTR": round(i_tr, 6),
                "barycentricShares": {"M": round(wm, 5), "T": round(wt, 5), "R": round(wr, 5)},
                "signInversion": sign_inv,
                "tugOfWarDirectVsCompetitionFlip": tug_of_war,
                "signInversionMarginLog2FC": round(sim_margin, 6),
                "rewiringMechanismClass": rewire_cls,
            }
            gene_decompositions.append(rec_g)
            if abs(ddy) >= 0.15 or sign_inv:
                ternary_coords.append(
                    {
                        "geneSymbol": g,
                        "wMirnomeM": round(wm, 5),
                        "wSpongePoolT": round(wt, 5),
                        "wStoichiometryR": round(wr, 5),
                        "absDeltaDeltaLog2FC": round(abs(ddy), 5),
                        "signInversion": sign_inv,
                        "rewiringMechanismClass": rewire_cls,
                    }
                )

    gene_decompositions.sort(key=lambda r: (-int(r["signInversion"]), -abs(float(r["deltaDeltaLog2FC"])), r["geneSymbol"]))
    ternary_coords.sort(key=lambda r: (-int(r["signInversion"]), -float(r["absDeltaDeltaLog2FC"]), r["geneSymbol"]))
    rewired_sig = [r for r in gene_decompositions if abs(float(r["deltaDeltaLog2FC"])) >= 0.25 or r["signInversion"]]

    return {
        "schema": "mirage_shapley_cell_state_rewiring_v1_24_1",
        "modelVersion": MODEL_VERSION,
        "stateA": state_a_name,
        "stateB": state_b_name,
        "tissueA": eff_tis_a,
        "tissueB": eff_tis_b,
        "conditionA": eff_cond_a,
        "conditionB": eff_cond_b,
        "tissues": {state_a_name: eff_tis_a, state_b_name: eff_tis_b},
        "conditions": {state_a_name: eff_cond_a, state_b_name: eff_cond_b},
        "perturbedMirna": perturbed_mirna,
        "effect": effect,
        "mirnaEvidenceTier": mirna_evidence_tier,
        "executionBackend": "single_connection_zero_tempdir_in_memory",
        "effectiveStoichiometryRatio": {state_a_name: round(rho_a, 6), state_b_name: round(rho_b, 6)},
        "uniqueCubeVerticesSolved": len(cube_cache),
        "coExpressedGeneCount": len(gene_decompositions),
        "lineageRestrictedExcludedCount": len(lineage_restricted),
        "significantRewiredGeneCount": len(rewired_sig),
        "signInversionGeneCount": sum(1 for r in gene_decompositions if r["signInversion"]),
        "tugOfWarSignInversionCount": sum(1 for r in gene_decompositions if r["tugOfWarDirectVsCompetitionFlip"]),
        "maxAbsShapleyAdditivityResidual": round(max_add_res, 15),
        "topRewiredGenes": rewired_sig[:50],
        "allCoExpressedDecompositions": gene_decompositions,
        "ternaryCoordinates": ternary_coords[:100],
        "lineageRestrictedGenes": lineage_restricted[:100],
    }


def render_cell_state_rewiring_svg(scrd_result: dict[str, Any]) -> str:
    """Render a CSP-clean (zero inline `style=`) SVG Ternary Attribution & Sign-Inversion Atlas."""
    st_a = html.escape(str(scrd_result.get("stateA") or "State_A"))
    st_b = html.escape(str(scrd_result.get("stateB") or "State_B"))
    mir = html.escape(str(scrd_result.get("perturbedMirna") or ""))
    pts = list(scrd_result.get("ternaryCoordinates") or [])[:40]
    # Equilateral triangle vertices in 520x360 canvas: Top = M (260, 52), Bottom-Left = T (90, 312), Bottom-Right = R (430, 312)
    ax_m = (260.0, 52.0)
    ax_t = (90.0, 312.0)
    ax_r = (430.0, 312.0)
    elems = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 360" width="520" height="360" role="img">',
        f'<title>MiRAGE 2^3 Shapley Cell-State Rewiring: {st_a} vs {st_b} ({mir})</title>',
        '<rect x="0" y="0" width="520" height="360" fill="#f8fafc" rx="10"/>',
        f'<text x="260" y="24" text-anchor="middle" font-family="sans-serif" font-size="13" font-weight="bold" fill="#0f172a">'
        f'2^3 Shapley Competition Rewiring: {st_a} -&gt; {st_b} ({mir})</text>',
        '<polygon points="260,52 90,312 430,312" fill="#ffffff" stroke="#64748b" stroke-width="1.5"/>',
        '<text x="260" y="42" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#0369a1">miRNome (M)</text>',
        '<text x="78" y="332" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#0f766e">mRNA Sponge (T)</text>',
        '<text x="442" y="332" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#7c3aed">Stoichiometry (R)</text>',
    ]
    for p in pts:
        wm = float(p["wMirnomeM"])
        wt = float(p["wSpongePoolT"])
        wr = float(p["wStoichiometryR"])
        cx = wm * ax_m[0] + wt * ax_t[0] + wr * ax_r[0]
        cy = wm * ax_m[1] + wt * ax_t[1] + wr * ax_r[1]
        rad = min(9.0, max(3.5, 3.0 + 6.5 * float(p["absDeltaDeltaLog2FC"])))
        fill = "#dc2626" if p.get("signInversion") else "#0284c7"
        gs = html.escape(str(p["geneSymbol"]))
        elems.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{rad:.1f}" fill="{fill}" fill-opacity="0.78" stroke="#0f172a" stroke-width="0.8">'
            f'<title>{gs}: |ddLog2FC|={p["absDeltaDeltaLog2FC"]}, M={wm:.2f}, T={wt:.2f}, R={wr:.2f}</title></circle>'
        )
    elems.append("</svg>")
    return "\n".join(elems)
