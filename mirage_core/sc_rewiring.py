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
from mirage_core.biophysics import calibrate_gene_channels
from mirage_core.io_sqlite import open_readonly_sqlite
from mirage_core.presets import DEFAULT_CANONICAL_PRESET_ID, resolve_preset_options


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
    if isinstance(mirna_input, str):
        txt_m = mirna_input
    else:
        lines = ["miRNA,count"] + [f"{k},{float(v)}" for k, v in mirna_input.items() if float(v) > 0.0]
        txt_m = "\n".join(lines) + "\n"
    parsed_rows, _ = A.parse_mirna_table(txt_m, alias_map)
    raw_w: dict[str, float] = {}
    for r_m in parsed_rows:
        raw_w[r_m.canonical_name] = raw_w.get(r_m.canonical_name, 0.0) + float(r_m.value)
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
    gap_nt = int(preset_opts.get("stericExclusionGapNt", 13))
    bg_sink = float(preset_opts.get("unindexedGuideBackgroundSinkCapacity", 0.35))
    apo_turn = float(preset_opts.get("apoAgo2TurnoverRatio", 2.5))
    cds_decoy = float(preset_opts.get("cdsDecoyDemandFraction", 0.30))
    sponge_frac = float(preset_opts.get("nonconservedSeedSpongeFraction", 0.25))
    post_eff_mode = str(preset_opts.get("postBindingEfficacyMode", "pure_context_orthogonal"))
    loc_acc_mode = str(preset_opts.get("localAccessibilityMode", "off"))
    amp_cal_mode = str(preset_opts.get("amplitudeCalibrationMode", "nested_cv_calibrated"))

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
    tf_mode_norm = str(tf_cascade_mode or "off").strip().lower()
    tf_eta = 0.0 if tf_mode_norm in {"off", "none", "disabled"} else (0.35 if tf_mode_norm == "chronic" else 0.12)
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
    tf_mode_norm = str(tf_cascade_mode or "off").strip().lower()
    tf_eta = 0.0 if tf_mode_norm in {"off", "none", "disabled"} else (0.35 if tf_mode_norm == "chronic" else 0.12)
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
        )
        d_ch = float(cal_chs["calibrated_perturbed_mirna_log2fc"])
        c_ch = (
            float(cal_chs["calibrated_sibling_family_log2fc"])
            + float(cal_chs["calibrated_other_mirnas_log2fc"])
            + float(cal_chs["calibrated_nonlinear_interaction_log2fc"])
        )
        out[gs] = {"total": y_cal, "direct": d_ch, "competition": c_ch, "tpm": tpm_a}
    return out, ff_a, ff_b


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
    tf_cascade_mode: str = "off",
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

        use_parallel_cube = bool(
            len(distinct_cks) >= 4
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
        else:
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
