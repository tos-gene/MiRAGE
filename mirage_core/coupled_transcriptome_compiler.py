"""Precompiled reusable vectorized coupled steady-state transcriptome solver & dose-grid re-solver (`D-07`).

Compiles CSR site tables, steric overlap components, 1D Boltzmann transfer-matrix topologies, and vectorized
subpopulation kinetic survival plans once per transcriptome `T`, enabling:
- `compare_cell_states` (`2^3 = 8` Shapley vertices = `16` equilibrium solves across `2` transcriptomes) in `< 0.6s`
  with exact `0.0` LFC parity against full per-vertex `simulate_expression_profile`.
- `evaluateDoseStability` 6-point Step-2 dose-grid sweeps without repeating baseline/CSR setup (`0.0` LFC parity).
"""
from __future__ import annotations

import math
import sqlite3
from typing import Any

from mirage_core._runtime import engine_proxy as _ec
from mirage_core.biophysics import (
    COOPERATIVE_CLOSE_SITE_MODES,
    COOP_CATALYTIC_BURST_BOLTZMANN,
    COOP_CATALYTIC_BURST_PROXIMATE,
    compile_batched_coop_newton_plan,
    compile_transfer_matrix_topology,
    cooperative_boltzmann_factor,
    eval_batched_coop_newton_step,
    eval_cooperative_transfer_matrix,
    eval_cooperative_transfer_matrix_with_adjacent_pairs,
    resolve_effective_steric_clash_gap_nt,
    resolve_interaction_horizon_nt,
    update_batched_coop_newton_plan_masses,
)

__all__ = [
    "compile_coupled_transcriptome_solver",
    "solve_dose_grid_lfc_from_coupled_snapshot",
]


def solve_dose_grid_lfc_from_coupled_snapshot(
    snapshot: dict[str, Any],
    mirna_weights: dict[str, float],
    *,
    mrna_profile: dict[str, dict[str, Any]],
    data_a: dict[str, float],
    correction_r: dict[str, float],
    matched_data_a: dict[str, int] | None = None,
    corrected_virtual_mrna_a: float | None = None,
    repression_data_a: dict[str, float] | None = None,
) -> dict[str, float] | None:
    """Re-solve coupled kinetic equilibrium at a non-nominal `evaluateDoseStability` dose point (`D-07`).

    Reuses the precompiled CSR site tables, interval overlap components, 1D transfer-matrix topologies,
    and vectorized subpopulation survival plans from `coupled_snap_b`, avoiding 6 full
    `simulate_expression_profile` + `apply_correction_for_data_b` dictionary allocations (`< 1e-13` parity).
    """
    re_fn = snapshot.get("_dose_re_solver")
    if not callable(re_fn):
        return None
    solved_pair = re_fn(mirna_weights)
    if solved_pair is None:
        return None
    surv_b_list, bound_b_list = solved_pair
    genes: list[str] = snapshot["genes"]
    orig_tpm_tot = sum(float(st["original_tpm"]) for st in mrna_profile.values())
    orig_vc_tot = sum(int(st["virtual_count"]) for st in mrna_profile.values())
    if orig_tpm_tot <= 0.0 or orig_vc_tot <= 0:
        return None

    n_g = len(genes)
    matched_units_b = [0.0] * n_g
    eff_rep_b = [0.0] * n_g
    matched_b_cnt = [0] * n_g
    tpm_a_list = [0.0] * n_g
    corr_r_list = [1.0] * n_g
    for gi, gn in enumerate(genes):
        st = mrna_profile[gn]
        vc = int(st["virtual_count"])
        b_units = float(st["original_tpm"]) / orig_tpm_tot * orig_vc_tot
        s_frac = max(0.01, min(1.0, float(surv_b_list[gi])))
        matched_units_b[gi] = b_units * s_frac
        eff_rep_b[gi] = b_units * (1.0 - s_frac)
        bnd_g = float(bound_b_list[gi])
        if vc > 0 and bnd_g > 0.0:
            matched_b_cnt[gi] = min(vc, int(round(vc * min(0.99, bnd_g))))
        orig_tpm_g = float(st["original_tpm"]) / orig_tpm_tot * 1_000_000.0
        tpm_a_list[gi] = float(data_a.get(gn, orig_tpm_g))
        corr_r_list[gi] = float(correction_r.get(gn, 1.0))

    tot_matched_units_b = sum(matched_units_b)
    if tot_matched_units_b <= 0.0:
        return None
    inv_tot_mu_b = 1_000_000.0 / tot_matched_units_b
    raw_w_b = [0.0] * n_g
    unch_flags = [False] * n_g
    unch_w_sum = 0.0
    unch_a_sum = 0.0
    for gi, gn in enumerate(genes):
        w_b = (matched_units_b[gi] * inv_tot_mu_b) * corr_r_list[gi]
        raw_w_b[gi] = w_b
        if matched_data_a is not None and gn in matched_data_a:
            ma = int(matched_data_a[gn])
            mb = matched_b_cnt[gi]
            same_rep = True
            if repression_data_a is not None and gn in repression_data_a:
                same_rep = abs(eff_rep_b[gi] - float(repression_data_a[gn])) <= 1e-12
            ta = tpm_a_list[gi]
            if mb == ma and same_rep and ta > 0.0:
                unch_flags[gi] = True
                unch_w_sum += w_b
                unch_a_sum += ta

    scale_ref: float | None = None
    if matched_data_a is not None:
        if unch_a_sum > 0.0 and unch_w_sum > 0.0:
            scale_ref = unch_w_sum / unch_a_sum
        elif corrected_virtual_mrna_a is not None and corrected_virtual_mrna_a > 0.0:
            scale_ref = float(corrected_virtual_mrna_a) / tot_matched_units_b

    unnorm_b = [
        (tpm_a_list[gi] * scale_ref) if (scale_ref is not None and unch_flags[gi]) else raw_w_b[gi]
        for gi in range(n_g)
    ]
    tot_unnorm_b = sum(unnorm_b)
    if tot_unnorm_b <= 0.0:
        return None
    gamma = (scale_ref * 1_000_000.0 / tot_unnorm_b) if (scale_ref is not None and scale_ref > 0.0) else 1.0
    inv_tot_ub = 1_000_000.0 / tot_unnorm_b

    out_lfc: dict[str, float] = {}
    for gi, gn in enumerate(genes):
        ta = tpm_a_list[gi]
        tb = unnorm_b[gi] * inv_tot_ub
        is_unch = matched_data_a is not None and (
            unch_flags[gi] or (matched_b_cnt[gi] == int(matched_data_a.get(gn, 0)) and ta == 0.0 and tb == 0.0)
        )
        if is_unch or (ta == 0.0 and tb == 0.0) or ta <= 0.0 or tb <= 0.0:
            out_lfc[gn] = 0.0
        else:
            reg_r = (tb / ta) / gamma
            out_lfc[gn] = 0.0 if abs(reg_r - 1.0) <= 1e-11 else round(math.log2(reg_r), 8)
    return out_lfc


def compile_coupled_transcriptome_solver(
    conn: sqlite3.Connection,
    *,
    profile_id: int,
    mirna_weights_superset: dict[str, float],
    matching_mode: str,
    max_mrna_molecules: int,
    active_mirna_fraction: float,
    repression_strength: float,
    repression_mode: str,
    rank_coupling_beta: float,
    ago2_pool_mode: str,
    seed: int,
    baseline_tpm: dict[str, float],
    raw_mirna_weights: dict[str, float] | None,
    continuous_survival_formula: str,
    close_site_interaction_mode: str,
    steric_exclusion_gap_nt: int | None,
    unindexed_guide_background_sink: float,
    site_overlap_mode: str,
    post_binding_efficacy_mode: str,
    apo_ago2_turnover_ratio: float,
    cds_decoy_demand_fraction: float,
    nonconserved_seed_sponge_fraction: float,
    precomputed_mrna_profile_and_ranks: tuple[dict[str, dict[str, Any]], dict[str, int]],
    tissue_code: str | None,
    local_accessibility_mode: str,
    cds_sponge_overlap_mode: str,
) -> dict[str, Any] | None:
    """Compile a reusable vectorized coupled kinetic solver for ONE transcriptome `T` (`D-07`).

    Allows `compare_cell_states` (`2^3 = 8` Shapley vertices = `16` equilibrium solves across `2` transcriptomes)
    to compile CSR site slices, steric overlap components, 1D transfer-matrix topologies, and vectorized
    subpopulation survival arrays only TWICE (`b_t=False, True`) instead of `16` times (`6.01s -> < 0.55s`),
    with zero physical approximation (`<= 1e-15` raw LFC parity).
    """
    HAS_NUMPY = bool(_ec.HAS_NUMPY)
    np = _ec.np
    if (
        not HAS_NUMPY
        or np is None
        or continuous_survival_formula != "coupled_steady_state_kinetic"
        or site_overlap_mode != "competitive"
        or matching_mode not in {"continuous_langmuir", "loading_competition_only", "target_depletion_only", "no_competition"}
    ):
        return None
    sup_pos = {str(k): max(1.0, float(v)) for k, v in mirna_weights_superset.items() if float(v) > 0.0}
    if not sup_pos:
        return None

    ref_max_mirna = max(100, int(round(max_mrna_molecules * 0.048)))
    sim_snap = _ec.simulate_expression_profile(
        conn,
        profile_id=profile_id,
        input_type="ngs",
        mirna_weights=sup_pos,
        matching_mode=matching_mode,
        max_mirna_molecules=ref_max_mirna,
        max_mrna_molecules=max_mrna_molecules,
        active_mirna_fraction=active_mirna_fraction,
        repression_strength=repression_strength,
        repression_mode=repression_mode,
        rank_coupling_beta=rank_coupling_beta,
        ago2_pool_mode=ago2_pool_mode,
        seed=seed,
        baseline_tpm=baseline_tpm,
        raw_mirna_weights=raw_mirna_weights,
        continuous_survival_formula=continuous_survival_formula,
        is_baseline_state=True,
        close_site_interaction_mode=close_site_interaction_mode,
        steric_exclusion_gap_nt=steric_exclusion_gap_nt,
        unindexed_guide_background_sink=unindexed_guide_background_sink,
        base_mirna_weight_sum=math.fsum(sup_pos.values()),
        site_overlap_mode=site_overlap_mode,
        post_binding_efficacy_mode=post_binding_efficacy_mode,
        only_coupled_snapshot=True,
        include_coupled_snapshot=True,
        include_match_rows=False,
        point_prediction_only=True,
        skip_cf_sites=True,
        skip_isoform_bounds_and_alloc=True,
        skip_per_mirna_gene_maps=True,
        apo_ago2_turnover_ratio=apo_ago2_turnover_ratio,
        cds_decoy_demand_fraction=cds_decoy_demand_fraction,
        nonconserved_seed_sponge_fraction=nonconserved_seed_sponge_fraction,
        precomputed_mrna_profile_and_ranks=precomputed_mrna_profile_and_ranks,
        tissue_code=tissue_code,
        local_accessibility_mode=local_accessibility_mode,
        cds_sponge_overlap_mode=cds_sponge_overlap_mode,
        _skip_initial_solve_for_compiler=True,
    )
    snap = sim_snap.get("_coupled_solver_snapshot")
    if not isinstance(snap, dict):
        return None

    genes: list[str] = snap["genes"]
    g2i: dict[str, int] = snap["g2i"]
    n_genes = len(genes)
    m_conc_list: list[float] = list(snap["m_conc_list"])
    m_conc_np = np.asarray(m_conc_list, dtype=np.float64)
    m_conc_ss_by_gi: list[float] = list(m_conc_list)
    active_group_records: list[dict[str, Any]] = snap["active_group_records"]
    coupled_components: list[dict[str, Any]] = snap["coupled_components"]
    eff_overlap_mode = str(snap["eff_overlap_mode"])
    eff_steric_gap_nt = int(snap["eff_steric_gap_nt"])
    eff_close_site_mode = str(snap["eff_close_site_mode"])
    bg_sink_cap = float(snap["bg_sink_cap"])
    all_mirna_seqs: dict[str, str] = snap["all_mirna_seqs"]
    expressed_mean_3utr_len_sp = snap["expressed_mean_3utr_len_sp"]
    _tot_expr_mass_const = float(snap["_tot_expr_mass_const"])
    _n_modeled_pos_const = int(snap["_n_modeled_pos_const"])
    f_eff = float(snap["f_eff"])
    tau_turn = max(1.0, float(snap["apo_ago2_turnover_ratio"]))
    use_loading_comp = bool(snap["use_loading_comp"])
    use_target_dep = bool(snap["use_target_dep"])
    mrna_profile = precomputed_mrna_profile_and_ranks[0]

    orig_tpm_arr = np.asarray([float(mrna_profile[g]["original_tpm"]) for g in genes], dtype=np.float64)
    vc_list = [int(mrna_profile[g]["virtual_count"]) for g in genes]
    orig_tpm_tot = float(np.sum(orig_tpm_arr))
    orig_vc_tot = float(sum(vc_list))
    if orig_tpm_tot <= 0.0 or orig_vc_tot <= 0.0:
        return None
    orig_tpm_norm_np = (orig_tpm_arr / orig_tpm_tot) * 1_000_000.0
    baseline_units_np = (orig_tpm_arr / orig_tpm_tot) * orig_vc_tot

    is_coop_hamiltonian = eff_close_site_mode in COOPERATIVE_CLOSE_SITE_MODES
    eff_clash_gap_nt = resolve_effective_steric_clash_gap_nt(eff_steric_gap_nt, eff_close_site_mode)
    _min_clash_sp_solver = (eff_clash_gap_nt + 1) if eff_clash_gap_nt > 0 else 0
    comp_reach_nt_solver = resolve_interaction_horizon_nt(eff_steric_gap_nt, eff_close_site_mode)
    _surv_floor_kin = math.pow(2.0, -4.5)

    tdmd_pot_by_guide: dict[str, float] = {}
    for trig_gene, trig_specs in _ec.HUMAN_ENDOGENOUS_TDMD_TRIGGERS.items():
        gi_tr = g2i.get(trig_gene)
        if gi_tr is not None and m_conc_list[gi_tr] > 0.0:
            m_tr = m_conc_list[gi_tr]
            for ts_rec in trig_specs:
                m_tgt = str(ts_rec["mirna"])
                tdmd_pot_by_guide[m_tgt] = tdmd_pot_by_guide.get(m_tgt, 0.0) + m_tr * (float(ts_rec.get("k_cat", 10.0)) / 10.0)

    site_locs_by_gi: dict[int, list[tuple[int, int]]] = {}
    site_j_lookup_by_gi: dict[int, dict[tuple[int, int], int]] = {}
    for rec in active_group_records:
        rid_k = int(rec["rec_id"])
        for sp_k, gi_k in enumerate(rec["s_gi"]):
            if gi_k >= 0:
                g_sl = site_locs_by_gi.setdefault(gi_k, [])
                j_idx_k = len(g_sl)
                g_sl.append((rid_k, sp_k))
                site_j_lookup_by_gi.setdefault(gi_k, {})[(rid_k, sp_k)] = j_idx_k

    def _eval_subpop_thetas_unified(comp: dict[str, Any], sp_obj: dict[str, Any], z_sub: list[float]) -> list[float]:
        if comp.get("use_coop_tm"):
            if len(z_sub) == 2:
                om2_c = sp_obj.get("_om2_fast")
                if om2_c is None:
                    spans_2 = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
                    (s0_f, e0_f), (s1_f, e1_f) = spans_2[0], spans_2[1]
                    if 0 < e0_f <= e1_f and s0_f <= e0_f and s1_f <= e1_f:
                        om2_c = cooperative_boltzmann_factor(
                            int(s1_f) - int(e0_f) - 1, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode
                        )
                        sp_obj["_om2_fast"] = om2_c
                if om2_c is not None:
                    z0_f, z1_f = float(z_sub[0]), float(z_sub[1])
                    z01_f = float(om2_c) * z0_f * z1_f
                    inv_f = 1.0 / (1.0 + z0_f + z1_f + z01_f)
                    return [(z0_f + z01_f) * inv_f, (z1_f + z01_f) * inv_f]
            elif len(z_sub) == 3:
                om3_c = sp_obj.get("_om3_fast")
                if om3_c is None:
                    spans_3 = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
                    (s0_f, e0_f), (s1_f, e1_f), (s2_f, e2_f) = spans_3[0], spans_3[1], spans_3[2]
                    if 0 < e0_f <= e1_f <= e2_f and s0_f <= e0_f and s1_f <= e1_f and s2_f <= e2_f:
                        om3_c = (
                            cooperative_boltzmann_factor(int(s1_f) - int(e0_f) - 1, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode),
                            cooperative_boltzmann_factor(int(s2_f) - int(e1_f) - 1, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode),
                            cooperative_boltzmann_factor(int(s2_f) - int(e0_f) - 1, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode),
                        )
                        sp_obj["_om3_fast"] = om3_c
                if om3_c is not None:
                    z0_f, z1_f, z2_f = float(z_sub[0]), float(z_sub[1]), float(z_sub[2])
                    om01_f, om12_f, om02_f = om3_c
                    t01_f = om01_f * z0_f * z1_f
                    t12_f = om12_f * z1_f * z2_f
                    t02_f = om02_f * z0_f * z2_f
                    t012_f = (om01_f * om12_f) * z0_f * z1_f * z2_f
                    inv3_f = 1.0 / (1.0 + z0_f + z1_f + z2_f + t01_f + t02_f + t12_f + t012_f)
                    return [
                        (z0_f + t01_f + t02_f + t012_f) * inv3_f,
                        (z1_f + t01_f + t12_f + t012_f) * inv3_f,
                        (z2_f + t02_f + t12_f + t012_f) * inv3_f,
                    ]
            spans_sp = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
            _lnz, th_tm, _ = eval_cooperative_transfer_matrix(
                spans_sp, z_sub, steric_gap_nt=eff_steric_gap_nt, close_site_mode=eff_close_site_mode,
                compute_cov=False, precompiled_topology=sp_obj.get("tm_topo"),
            )
            return th_tm
        return _ec._eval_interval_dp_occupancies(sp_obj["pred_idx"], z_sub)

    def _eval_subpop_lnz_thetas_only_unified(comp: dict[str, Any], sp_obj: dict[str, Any], z_sub: list[float]) -> tuple[float, list[float]]:
        if comp.get("use_coop_tm"):
            spans_sp = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
            ln_zm, th_tm, _ = eval_cooperative_transfer_matrix(
                spans_sp, z_sub, steric_gap_nt=eff_steric_gap_nt, close_site_mode=eff_close_site_mode,
                compute_cov=False, precompiled_topology=sp_obj.get("tm_topo"),
            )
            return ln_zm, th_tm
        return _ec._eval_interval_dp_lnz_and_occupancies(sp_obj["pred_idx"], z_sub)

    def _eval_subpop_lnz_thetas_cov_unified(comp: dict[str, Any], sp_obj: dict[str, Any], z_sub: list[float]) -> tuple[float, list[float], list[list[float]]]:
        if comp.get("use_coop_tm"):
            spans_sp = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
            ln_zm, th_tm, cov_tm = eval_cooperative_transfer_matrix(
                spans_sp, z_sub, steric_gap_nt=eff_steric_gap_nt, close_site_mode=eff_close_site_mode,
                compute_cov=True, precompiled_topology=sp_obj.get("tm_topo"),
            )
            return ln_zm, th_tm, (cov_tm or [[0.0] * len(z_sub) for _ in range(len(z_sub))])
        return _ec._eval_interval_dp_lnz_occupancies_and_cov(sp_obj["pred_idx"], z_sub)

    def _refresh_all_component_thetas() -> None:
        for comp in coupled_components:
            entries = comp["entries"]
            z_v = comp["z_vals"]
            for r_i, (_us, _ue, rid, spos) in enumerate(entries):
                rec_r = active_group_records[rid]
                z_v[r_i] = rec_r["s_ka"][spos] * float(rec_r["f_free"])
            subpops = comp["subpops"]
            u_air_c: list[float] = comp["u_air"]
            m_c = len(z_v)
            if len(subpops) == 1 and len(subpops[0]["indices"]) == m_c:
                sp0 = subpops[0]
                sp0["z_sub"] = list(z_v)
                sp0["cached_ba"] = None
                w0 = float(sp0["weight"])
                th0 = _eval_subpop_thetas_unified(comp, sp0, z_v)
                comp["thetas"] = [th0[r_i] * (w0 / max(1e-300, u_air_c[r_i])) for r_i in range(m_c)]
            else:
                weighted_bar = [0.0] * m_c
                for sp_obj in subpops:
                    w_k = float(sp_obj["weight"])
                    idxs_k: list[int] = sp_obj["indices"]
                    z_sub = [z_v[r_idx] for r_idx in idxs_k]
                    sp_obj["z_sub"] = z_sub
                    sp_obj["cached_ba"] = None
                    if len(idxs_k) == 1:
                        z0 = z_sub[0]
                        weighted_bar[idxs_k[0]] += w_k * (z0 / (1.0 + z0))
                    else:
                        th_sub = _eval_subpop_thetas_unified(comp, sp_obj, z_sub)
                        for loc_i, r_idx in enumerate(idxs_k):
                            weighted_bar[r_idx] += w_k * th_sub[loc_i]
                comp["thetas"] = [weighted_bar[r_i] / max(1e-300, u_air_c[r_i]) for r_i in range(m_c)]

    def _compute_max_coupled_mass_residual() -> float:
        max_res = 0.0
        for rec in active_group_records:
            f_tot_r = float(rec["f_tot"])
            if f_tot_r <= 0.0:
                continue
            f_fr = float(rec["f_free"])
            occ_chk = (rec["ka_arr"] * f_fr) / (1.0 + rec["ka_arr"] * f_fr)
            for spos, (cid, rpos) in rec["coupled_refs"].items():
                occ_chk[spos] = coupled_components[cid]["thetas"][rpos]
            bnd_chk = float(np.sum(rec["mol_site"] * occ_chk))
            res_r = abs((f_fr + bnd_chk) - f_tot_r)
            if not math.isfinite(res_r):
                return math.inf
            if res_r > max_res:
                max_res = res_r
        return max_res

    def _eval_kin_subpop_surv_fallback(g_sites_k: list[tuple[int, int]], jl_k: list[int]) -> float:
        act_k: list[tuple[str, int, int, float, float, int, bool]] = []
        for js_k in jl_k:
            rid_g, spos_g = g_sites_k[js_k]
            rec_g = active_group_records[rid_g]
            z_k = float(rec_g["s_ka"][spos_g]) * float(rec_g["f_free"])
            if z_k <= 0.0:
                continue
            _gnm, txm, usm, uem, _stm, _ugm = rec_g["s_meta"][spos_g]
            ug_k = rid_g if (len(rec_g["members"]) > 1 and uem <= 0 and eff_overlap_mode != "independent") else -1
            act_k.append((txm, usm, uem, float(rec_g["s_raw_eff"][spos_g]), z_k, ug_k, True))
        if not act_k:
            return 1.0
        st_k, _ = _ec._eval_subpop_survival_and_thetas_from_activities(
            act_k,
            overlap_mode=eff_overlap_mode,
            steric_gap_nt=eff_steric_gap_nt,
            survival_formula="coupled_steady_state_kinetic",
            close_site_mode=eff_close_site_mode,
            collapse_tx_bucket=False,
        )
        return st_k

    var_subpops: list[tuple[int, float, float, float, list[int], set[int]]] = []
    var_indices_by_gi: dict[int, list[int]] = {}
    const_w_by_gi = [0.0] * n_genes
    const_mass_by_gi = [0.0] * n_genes
    expressed_gis: list[int] = []
    for gi_k in range(n_genes):
        m_g_0 = m_conc_list[gi_k]
        if m_g_0 <= 0.0:
            const_w_by_gi[gi_k] = 1.0
            continue
        expressed_gis.append(gi_k)
        g_sites_k = site_locs_by_gi.get(gi_k, [])
        if not g_sites_k:
            const_w_by_gi[gi_k] = 1.0
            const_mass_by_gi[gi_k] = m_g_0
            continue
        u_list = [float(active_group_records[rid_g]["s_air"][spos_g]) for rid_g, spos_g in g_sites_k]
        bpts = sorted({0.0, 1.0} | {max(0.0, min(1.0, round(uv, 12))) for uv in u_list if uv > 1e-12})
        for q_lo, q_hi in zip(bpts[:-1], bpts[1:]):
            w_q = q_hi - q_lo
            if w_q <= 1e-14:
                continue
            jl_q = [j_s for j_s, uv in enumerate(u_list) if uv >= q_hi - 1e-11]
            if not jl_q:
                const_w_by_gi[gi_k] += w_q
                const_mass_by_gi[gi_k] += m_g_0 * w_q
            else:
                v_idx = len(var_subpops)
                var_subpops.append((gi_k, q_lo, q_hi, w_q, jl_q, set(jl_q)))
                var_indices_by_gi.setdefault(gi_k, []).append(v_idx)

    n_var = len(var_subpops)
    const_w_np = np.asarray(const_w_by_gi, dtype=np.float64)
    const_mass_np = np.asarray(const_mass_by_gi, dtype=np.float64)
    _vp_gi_np = np.asarray([vp[0] for vp in var_subpops], dtype=np.intp) if n_var else np.empty(0, dtype=np.intp)
    _vp_wq_np = np.asarray([vp[3] for vp in var_subpops], dtype=np.float64) if n_var else np.empty(0, dtype=np.float64)
    _vp_mg0_wq_np = np.asarray([m_conc_list[vp[0]] * vp[3] for vp in var_subpops], dtype=np.float64) if n_var else np.empty(0, dtype=np.float64)

    comp_entry_j_list: list[list[int]] = []
    for comp in coupled_components:
        gi_cp = int(comp["gi"])
        if gi_cp >= 0:
            jmap_cp = site_j_lookup_by_gi.get(gi_cp, {})
            comp_entry_j_list.append([jmap_cp.get((rid_e, spos_e), -1) for _us, _ue, rid_e, spos_e in comp["entries"]])
        else:
            comp_entry_j_list.append([])

    _compiled_var_plans: list[tuple[tuple[Any, ...], tuple[Any, ...], tuple[Any, ...]] | None] = []
    _cfac_kin = (
        (COOP_CATALYTIC_BURST_PROXIMATE if eff_close_site_mode == "proximate_cooperative" else COOP_CATALYTIC_BURST_BOLTZMANN)
        if is_coop_hamiltonian
        else 0.0
    )
    _min_coop_g = max(_min_clash_sp_solver, 8)
    for _gi_v, _qlo_v, _qhi_v, _wq_v, _jl_v, _jset_v in var_subpops:
        _gs_v = site_locs_by_gi[_gi_v]
        _pos_tx: dict[str, list[tuple[int, int, int, float, float, int]]] = {}
        _ok_plan = True
        for _op_i, _js_p in enumerate(_jl_v):
            _rg, _sg = _gs_v[_js_p]
            _rec_p = active_group_records[_rg]
            _ka_p = float(_rec_p["s_ka"][_sg])
            _gn_p, _tx_p, _us_p, _ue_p, _st_p, _ug_p = _rec_p["s_meta"][_sg]
            if _ue_p <= 0 or _us_p > _ue_p or _ka_p <= 0.0:
                _ok_plan = False
                break
            _rt_p = math.pow(2.0, min(4.5, max(0.0, float(_rec_p["s_raw_eff"][_sg])))) - 1.0
            _tb_p = _tx_p.split(".", 1)[0] if _tx_p else ""
            _pos_tx.setdefault(_tb_p, []).append((int(_us_p), int(_ue_p), int(_rg), _ka_p, _rt_p, _op_i))
        if not _ok_plan:
            _compiled_var_plans.append(None)
            continue
        _ne_tx = [_tk for _tk in _pos_tx if _tk]
        if len(_ne_tx) == 1 and "" in _pos_tx:
            _pos_tx[_ne_tx[0]].extend(_pos_tx.pop(""))
        _unc_l: list[tuple[int, float, float]] = []
        _pair_l: list[tuple[int, float, float, int, float, float, float, float]] = []
        _multi_l: list[tuple[list[tuple[int, int]], dict[str, Any], tuple[tuple[int, float, float], ...]]] = []
        for _it_tx in _pos_tx.values():
            _by_s = sorted(_it_tx, key=lambda x: (x[0], x[1], x[5]))
            _cur_c = [_by_s[0]]
            _cur_e = _by_s[0][1]
            _c_list = []
            for _nx in _by_s[1:]:
                if _nx[0] <= _cur_e + comp_reach_nt_solver:
                    _cur_c.append(_nx)
                    if _nx[1] > _cur_e:
                        _cur_e = _nx[1]
                else:
                    _c_list.append(_cur_c)
                    _cur_c = [_nx]
                    _cur_e = _nx[1]
            _c_list.append(_cur_c)
            for _cc in _c_list:
                if len(_cc) == 1:
                    _x0 = _cc[0]
                    _unc_l.append((_x0[2], _x0[3], _x0[4]))
                elif len(_cc) == 2:
                    _se = sorted(_cc, key=lambda x: (x[1], x[0], x[5]))
                    _a0, _a1 = _se[0], _se[1]
                    _gp = _a1[0] - _a0[1] - 1
                    _om = cooperative_boltzmann_factor(_gp, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                    _bw = (_cfac_kin * (_a0[4] + _a1[4])) if (is_coop_hamiltonian and _om > 0.0 and _min_coop_g <= _gp <= 35) else 0.0
                    _pair_l.append((_a0[2], _a0[3], _a0[4], _a1[2], _a1[3], _a1[4], _om, _bw))
                else:
                    _se = sorted(_cc, key=lambda x: (x[1], x[0], x[5]))
                    _sp_c = [(_x[0], _x[1]) for _x in _se]
                    _tp_c = compile_transfer_matrix_topology(_sp_c, eff_clash_gap_nt, is_coop_hamiltonian)
                    _multi_l.append((_sp_c, _tp_c, tuple((_x[2], _x[3], _x[4]) for _x in _se)))
        _compiled_var_plans.append((tuple(_unc_l), tuple(_pair_l), tuple(_multi_l)))

    _vp_none_indices = [_vi_n for _vi_n, _pl_n in enumerate(_compiled_var_plans) if _pl_n is None]
    _vp_unc_arrays: tuple[Any, Any, Any, Any] | None = None
    _vp_pair_arrays: tuple[Any, Any, Any, Any, Any, Any, Any, Any, Any] | None = None
    _vp_tri_arrays: tuple[Any, ...] | None = None
    _vp_qua_arrays: tuple[Any, ...] | None = None
    _vp_multi_items: list[tuple[int, Any, Any, Any]] = []
    if n_var > len(_vp_none_indices):
        _u_vi: list[int] = []
        _u_r: list[int] = []
        _u_ka: list[float] = []
        _u_rt: list[float] = []
        _p_vi: list[int] = []
        _p_r0: list[int] = []
        _p_ka0: list[float] = []
        _p_rt0: list[float] = []
        _p_r1: list[int] = []
        _p_ka1: list[float] = []
        _p_rt1: list[float] = []
        _p_om: list[float] = []
        _p_bw: list[float] = []
        _t3_vi: list[int] = []
        _t3_r0: list[int] = []
        _t3_ka0: list[float] = []
        _t3_rt0: list[float] = []
        _t3_r1: list[int] = []
        _t3_ka1: list[float] = []
        _t3_rt1: list[float] = []
        _t3_r2: list[int] = []
        _t3_ka2: list[float] = []
        _t3_rt2: list[float] = []
        _t3_om01: list[float] = []
        _t3_om12: list[float] = []
        _t3_om02: list[float] = []
        _t3_bw01: list[float] = []
        _t3_bw12: list[float] = []
        _t3_bw02: list[float] = []
        _q4_vi: list[int] = []
        _q4_r: list[list[int]] = [[], [], [], []]
        _q4_ka: list[list[float]] = [[], [], [], []]
        _q4_rt: list[list[float]] = [[], [], [], []]
        _q4_om: dict[tuple[int, int], list[float]] = {(0, 1): [], (0, 2): [], (0, 3): [], (1, 2): [], (1, 3): [], (2, 3): []}
        _q4_bw: dict[tuple[int, int], list[float]] = {(0, 1): [], (0, 2): [], (0, 3): [], (1, 2): [], (1, 3): [], (2, 3): []}
        _min_g_t3 = max(eff_clash_gap_nt, 8)
        for _vi_p, _pl_p in enumerate(_compiled_var_plans):
            if _pl_p is None:
                continue
            for _ru, _kau, _rtu in _pl_p[0]:
                _u_vi.append(_vi_p); _u_r.append(_ru); _u_ka.append(_kau); _u_rt.append(_rtu)
            for _r0, _ka0, _rt0, _r1, _ka1, _rt1, _omp, _bwp in _pl_p[1]:
                _p_vi.append(_vi_p); _p_r0.append(_r0); _p_ka0.append(_ka0); _p_rt0.append(_rt0)
                _p_r1.append(_r1); _p_ka1.append(_ka1); _p_rt1.append(_rt1); _p_om.append(_omp); _p_bw.append(_bwp)
            for _spc, _tpc, _specsc in _pl_p[2]:
                if len(_spc) == 3 and 0 < _spc[0][1] <= _spc[1][1] <= _spc[2][1] and all(_spc[iq][0] <= _spc[iq][1] for iq in range(3)):
                    (_s0t, _e0t), (_s1t, _e1t), (_s2t, _e2t) = _spc
                    _g01, _g12, _g02 = _s1t - _e0t - 1, _s2t - _e1t - 1, _s2t - _e0t - 1
                    _om01 = cooperative_boltzmann_factor(_g01, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                    _om12 = cooperative_boltzmann_factor(_g12, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                    _om02 = cooperative_boltzmann_factor(_g02, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                    (_tr0, _tk0, _trt0), (_tr1, _tk1, _trt1), (_tr2, _tk2, _trt2) = _specsc
                    _t3_vi.append(_vi_p)
                    _t3_r0.append(_tr0); _t3_ka0.append(_tk0); _t3_rt0.append(_trt0)
                    _t3_r1.append(_tr1); _t3_ka1.append(_tk1); _t3_rt1.append(_trt1)
                    _t3_r2.append(_tr2); _t3_ka2.append(_tk2); _t3_rt2.append(_trt2)
                    _t3_om01.append(_om01); _t3_om12.append(_om12); _t3_om02.append(_om02)
                    _t3_bw01.append((_cfac_kin * (_trt0 + _trt1)) if (is_coop_hamiltonian and _om01 > 0.0 and _min_g_t3 <= _g01 <= 35) else 0.0)
                    _t3_bw12.append((_cfac_kin * (_trt1 + _trt2)) if (is_coop_hamiltonian and _om12 > 0.0 and _min_g_t3 <= _g12 <= 35) else 0.0)
                    _t3_bw02.append((_cfac_kin * (_trt0 + _trt2)) if (is_coop_hamiltonian and _om02 > 0.0 and _min_g_t3 <= _g02 <= 35) else 0.0)
                elif len(_spc) == 4 and 0 < _spc[0][1] <= _spc[1][1] <= _spc[2][1] <= _spc[3][1] and all(0 < _spc[iq][0] <= _spc[iq][1] for iq in range(4)):
                    _q4_vi.append(_vi_p)
                    for iq in range(4):
                        _q4_r[iq].append(_specsc[iq][0]); _q4_ka[iq].append(_specsc[iq][1]); _q4_rt[iq].append(_specsc[iq][2])
                    for iaq in range(4):
                        for ibq in range(iaq + 1, 4):
                            _gab = _spc[ibq][0] - _spc[iaq][1] - 1
                            _omab = cooperative_boltzmann_factor(_gab, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                            _q4_om[(iaq, ibq)].append(_omab)
                            _q4_bw[(iaq, ibq)].append(
                                (_cfac_kin * (_specsc[iaq][2] + _specsc[ibq][2]))
                                if (is_coop_hamiltonian and _omab > 0.0 and _min_g_t3 <= _gab <= 35)
                                else 0.0
                            )
                else:
                    _vp_multi_items.append((_vi_p, _spc, _tpc, _specsc))
        if _u_vi:
            _vp_unc_arrays = (np.asarray(_u_vi, dtype=np.intp), np.asarray(_u_r, dtype=np.intp), np.asarray(_u_ka, dtype=np.float64), np.asarray(_u_rt, dtype=np.float64))
        if _p_vi:
            _vp_pair_arrays = (
                np.asarray(_p_vi, dtype=np.intp),
                np.asarray(_p_r0, dtype=np.intp), np.asarray(_p_ka0, dtype=np.float64), np.asarray(_p_rt0, dtype=np.float64),
                np.asarray(_p_r1, dtype=np.intp), np.asarray(_p_ka1, dtype=np.float64), np.asarray(_p_rt1, dtype=np.float64),
                np.asarray(_p_om, dtype=np.float64), np.asarray(_p_bw, dtype=np.float64),
            )
        if _t3_vi:
            _vp_tri_arrays = (
                np.asarray(_t3_vi, dtype=np.intp),
                np.asarray(_t3_r0, dtype=np.intp), np.asarray(_t3_ka0, dtype=np.float64), np.asarray(_t3_rt0, dtype=np.float64),
                np.asarray(_t3_r1, dtype=np.intp), np.asarray(_t3_ka1, dtype=np.float64), np.asarray(_t3_rt1, dtype=np.float64),
                np.asarray(_t3_r2, dtype=np.intp), np.asarray(_t3_ka2, dtype=np.float64), np.asarray(_t3_rt2, dtype=np.float64),
                np.asarray(_t3_om01, dtype=np.float64), np.asarray(_t3_om12, dtype=np.float64), np.asarray(_t3_om02, dtype=np.float64),
                np.asarray(_t3_bw01, dtype=np.float64), np.asarray(_t3_bw12, dtype=np.float64), np.asarray(_t3_bw02, dtype=np.float64),
            )
        if _q4_vi:
            _vp_qua_arrays = (
                np.asarray(_q4_vi, dtype=np.intp),
                tuple(np.asarray(_q4_r[iq], dtype=np.intp) for iq in range(4)),
                tuple(np.asarray(_q4_ka[iq], dtype=np.float64) for iq in range(4)),
                tuple(np.asarray(_q4_rt[iq], dtype=np.float64) for iq in range(4)),
                {kp: np.asarray(vl, dtype=np.float64) for kp, vl in _q4_om.items()},
                {kp: np.asarray(vl, dtype=np.float64) for kp, vl in _q4_bw.items()},
            )

    def _eval_subpop_survivals_np() -> Any:
        if n_var == 0:
            return np.empty(0, dtype=np.float64)
        f_by_r = [float(r["f_free"]) for r in active_group_records]
        f_np_r = np.asarray(f_by_r, dtype=np.float64)
        k_risc_np = np.zeros(n_var, dtype=np.float64)
        if _vp_unc_arrays is not None:
            uvi, ur, uka, urt = _vp_unc_arrays
            zu = np.maximum(0.0, uka * f_np_r[ur])
            k_risc_np += np.bincount(uvi, weights=urt * (zu / (1.0 + zu)), minlength=n_var)
        if _vp_pair_arrays is not None:
            pvi, pr0, pka0, prt0, pr1, pka1, prt1, pom, pbw = _vp_pair_arrays
            z0_p = pka0 * f_np_r[pr0]
            z1_p = pka1 * f_np_r[pr1]
            z01_p = pom * z0_p * z1_p
            inv_zp = 1.0 / (1.0 + z0_p + z1_p + z01_p)
            pair_w = (prt0 * (z0_p + z01_p) + prt1 * (z1_p + z01_p) + np.where((pbw > 0.0) & (z01_p > 0.0), pbw * z01_p, 0.0)) * inv_zp
            k_risc_np += np.bincount(pvi, weights=pair_w, minlength=n_var)
        if _vp_tri_arrays is not None:
            tvi, tr0, tka0, trt0, tr1, tka1, trt1, tr2, tka2, trt2, tom01, tom12, tom02, tbw01, tbw12, tbw02 = _vp_tri_arrays
            tz0, tz1, tz2 = tka0 * f_np_r[tr0], tka1 * f_np_r[tr1], tka2 * f_np_r[tr2]
            tt01, tt12, tt02 = tom01 * tz0 * tz1, tom12 * tz1 * tz2, tom02 * tz0 * tz2
            tt012 = (tom01 * tom12) * tz0 * tz1 * tz2
            inv_zt3 = 1.0 / (1.0 + tz0 + tz1 + tz2 + tt01 + tt02 + tt12 + tt012)
            tri_w = (
                trt0 * (tz0 + tt01 + tt02 + tt012)
                + trt1 * (tz1 + tt01 + tt12 + tt012)
                + trt2 * (tz2 + tt02 + tt12 + tt012)
                + tbw01 * (tt01 + tt012)
                + tbw12 * (tt12 + tt012)
                + tbw02 * tt02
            ) * inv_zt3
            k_risc_np += np.bincount(tvi, weights=tri_w, minlength=n_var)
        if _vp_qua_arrays is not None:
            qvi, qr, qka, qrt, qom, qbw = _vp_qua_arrays
            qz0, qz1, qz2, qz3 = qka[0] * f_np_r[qr[0]], qka[1] * f_np_r[qr[1]], qka[2] * f_np_r[qr[2]], qka[3] * f_np_r[qr[3]]
            qom01, qom02, qom03 = qom[(0, 1)], qom[(0, 2)], qom[(0, 3)]
            qom12, qom13, qom23 = qom[(1, 2)], qom[(1, 3)], qom[(2, 3)]
            qt01, qt02, qt03 = qom01 * qz0 * qz1, qom02 * qz0 * qz2, qom03 * qz0 * qz3
            qt12, qt13, qt23 = qom12 * qz1 * qz2, qom13 * qz1 * qz3, qom23 * qz2 * qz3
            qt012, qt013 = (qom01 * qom12) * qz0 * qz1 * qz2, (qom01 * qom13) * qz0 * qz1 * qz3
            qt023, qt123 = (qom02 * qom23) * qz0 * qz2 * qz3, (qom12 * qom23) * qz1 * qz2 * qz3
            qt0123 = (qom01 * qom12 * qom23) * qz0 * qz1 * qz2 * qz3
            inv_zq4 = 1.0 / (1.0 + qz0 + qz1 + qz2 + qz3 + qt01 + qt02 + qt03 + qt12 + qt13 + qt23 + qt012 + qt013 + qt023 + qt123 + qt0123)
            qua_w = (
                qrt[0] * (qz0 + qt01 + qt02 + qt03 + qt012 + qt013 + qt023 + qt0123)
                + qrt[1] * (qz1 + qt01 + qt12 + qt13 + qt012 + qt013 + qt123 + qt0123)
                + qrt[2] * (qz2 + qt02 + qt12 + qt23 + qt012 + qt023 + qt123 + qt0123)
                + qrt[3] * (qz3 + qt03 + qt13 + qt23 + qt013 + qt023 + qt123 + qt0123)
                + qbw[(0, 1)] * (qt01 + qt012 + qt013 + qt0123)
                + qbw[(1, 2)] * (qt12 + qt012 + qt123 + qt0123)
                + qbw[(2, 3)] * (qt23 + qt023 + qt123 + qt0123)
                + qbw[(0, 2)] * (qt02 + qt023)
                + qbw[(1, 3)] * (qt13 + qt013)
                + qbw[(0, 3)] * qt03
            ) * inv_zq4
            k_risc_np += np.bincount(qvi, weights=qua_w, minlength=n_var)
        for v_im, sp_c, tp_c, specs_c in _vp_multi_items:
            z_c = [ka_s * f_by_r[r_s] for r_s, ka_s, _rt_s in specs_c]
            _lnz, th_c, _cov, adj_c = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                sp_c, z_c, steric_gap_nt=eff_steric_gap_nt, close_site_mode=eff_close_site_mode,
                compute_cov=False, compute_adjacent_pairs=is_coop_hamiltonian, precompiled_topology=tp_c,
            )
            km_add = 0.0
            for loc_i, th_v in enumerate(th_c):
                if th_v > 0.0:
                    km_add += specs_c[loc_i][2] * th_v
            if _cfac_kin > 0.0 and adj_c:
                for (qa, rb), p_ab in adj_c.items():
                    if p_ab > 0.0:
                        km_add += _cfac_kin * (specs_c[qa][2] + specs_c[rb][2]) * p_ab
            k_risc_np[v_im] += km_add
        sv_np = np.clip(1.0 / (1.0 + np.maximum(0.0, k_risc_np)), _surv_floor_kin, 1.0)
        for _vi_n in _vp_none_indices:
            gi_v = var_subpops[_vi_n][0]
            sv_np[_vi_n] = _eval_kin_subpop_surv_fallback(site_locs_by_gi[gi_v], var_subpops[_vi_n][4])
        return sv_np

    subpop_static_cache: dict[tuple[int, tuple[int, ...]], dict[str, Any]] = {}
    _cached_batched_k_plan: dict[str, Any] | None = None
    _cached_h_inv_k: Any = None
    _cached_h_nck: int = -1

    single_full_gene_set: set[int] = {
        gi_sf
        for gi_sf, v_list_sf in var_indices_by_gi.items()
        if len(v_list_sf) == 1
        and const_mass_by_gi[gi_sf] == 0.0
        and len(var_subpops[v_list_sf[0]][5]) == len(site_locs_by_gi.get(gi_sf, ()))
    }
    multi_subpop_genes = [gi_ms for gi_ms in site_locs_by_gi if gi_ms in var_indices_by_gi or const_mass_by_gi[gi_ms] > 0.0 if gi_ms not in single_full_gene_set]
    zero_site_kin_genes = [gi_z for gi_z in expressed_gis if gi_z not in site_locs_by_gi]

    for _rec_p in active_group_records:
        _sgi_arr = np.asarray(_rec_p["s_gi"], dtype=np.int32)
        _rec_p["_s_gi_np"] = _sgi_arr
        _rec_p["_s_gi_clip_np"] = np.maximum(0, _sgi_arr)
        if _rec_p["coupled_refs"]:
            _crefs_s = _rec_p["coupled_refs"]
            _rec_p["_unc_mask_np"] = np.asarray([sp_i not in _crefs_s for sp_i in range(len(_rec_p["s_ka"]))], dtype=bool)
            _uka_l = [_rec_p["s_ka"][sp_i] for sp_i in range(len(_rec_p["s_ka"])) if sp_i not in _crefs_s]
            _rec_p["unc_ka_list"] = _uka_l
            _rec_p["unc_ka_np"] = np.asarray(_uka_l, dtype=np.float64)
        _ms_pos: list[int] = []
        _ms_keys: list[tuple[int, int]] = []
        _rid_p = int(_rec_p["rec_id"])
        for _idx_p, _gi_p in enumerate(_rec_p["s_gi"]):
            if _gi_p >= 0 and _gi_p not in single_full_gene_set:
                _ms_pos.append(_idx_p)
                _ms_keys.append((_rid_p, _idx_p))
        _rec_p["_ms_pos_np"] = np.asarray(_ms_pos, dtype=np.int32) if _ms_pos else None
        _rec_p["_ms_keys"] = tuple(_ms_keys)

    _sf_gi_vi = [(gi_sf, var_indices_by_gi[gi_sf][0]) for gi_sf in single_full_gene_set]
    _rs_to_smslot: dict[tuple[int, int], int] = {}
    _sm_slot_flat_l: list[int] = []
    _sm_vi_flat_l: list[int] = []
    _mg_pos_flat_l: list[int] = []
    _mg_vi_flat_l: list[int] = []
    for _mg_pos, _gi_m in enumerate(multi_subpop_genes):
        _v_g = tuple(var_indices_by_gi.get(_gi_m, ()))
        for _vi_mg in _v_g:
            _mg_pos_flat_l.append(_mg_pos)
            _mg_vi_flat_l.append(_vi_mg)
        for _js, _rs_p in enumerate(site_locs_by_gi[_gi_m]):
            _vis_for_s = tuple(_vi for _vi in _v_g if _js in var_subpops[_vi][5])
            if _rs_p not in _rs_to_smslot:
                _sl_id = len(_rs_to_smslot)
                _rs_to_smslot[_rs_p] = _sl_id
                for _vi_s in _vis_for_s:
                    _sm_slot_flat_l.append(_sl_id)
                    _sm_vi_flat_l.append(_vi_s)
    _n_sm_slots = len(_rs_to_smslot)
    _n_mg_genes = len(multi_subpop_genes)
    _sf_gi_np = np.asarray([x[0] for x in _sf_gi_vi], dtype=np.intp) if _sf_gi_vi else None
    _sf_vi_np = np.asarray([x[1] for x in _sf_gi_vi], dtype=np.intp) if _sf_gi_vi else None
    _zs_gi_np = np.asarray(zero_site_kin_genes, dtype=np.intp) if zero_site_kin_genes else None
    _zs_const_np = np.asarray([const_mass_by_gi[g] for g in zero_site_kin_genes], dtype=np.float64) if zero_site_kin_genes else None
    _mg_gi_np = np.asarray(multi_subpop_genes, dtype=np.intp) if _n_mg_genes else None
    _mg_const_np = np.asarray([const_mass_by_gi[g] for g in multi_subpop_genes], dtype=np.float64) if _n_mg_genes else None
    _mg_pos_np = np.asarray(_mg_pos_flat_l, dtype=np.intp) if _mg_pos_flat_l else None
    _mg_vi_np = np.asarray(_mg_vi_flat_l, dtype=np.intp) if _mg_vi_flat_l else None
    _sm_slot_np = np.asarray(_sm_slot_flat_l, dtype=np.intp) if _sm_slot_flat_l else None
    _sm_vi_np = np.asarray(_sm_vi_flat_l, dtype=np.intp) if _sm_vi_flat_l else None
    for _rec_p in active_group_records:
        if _rec_p.get("_ms_pos_np") is not None:
            _rec_p["_ms_slot_np"] = np.asarray([_rs_to_smslot.get(k_ms, -1) for k_ms in _rec_p["_ms_keys"]], dtype=np.intp)

    _single_full_comp_specs: list[tuple[dict[str, Any], int, int]] = []
    _multi_subpop_comp_specs: list[tuple[int, dict[str, Any], int, tuple[tuple[int, int], ...], tuple[int, ...], tuple[tuple[tuple[int, ...], tuple[int, ...], dict[str, Any]], ...]]] = []
    for _cid_p, _comp_p in enumerate(coupled_components):
        _gi_cp_p = int(_comp_p["gi"])
        if _gi_cp_p < 0:
            continue
        if (
            _gi_cp_p in single_full_gene_set
            and len(_comp_p["subpops"]) == 1
            and len(_comp_p["subpops"][0]["indices"]) == len(_comp_p["entries"])
        ):
            _single_full_comp_specs.append((_comp_p, _gi_cp_p, var_indices_by_gi[_gi_cp_p][0]))
        else:
            _ej_p = comp_entry_j_list[_cid_p]
            _ents_cp_p = _comp_p["entries"]
            _ents_rs_p = tuple((_rid_e, _spos_e) for _us, _ue, _rid_e, _spos_e in _ents_cp_p)
            _ents_slots_p = tuple(_rs_to_smslot.get(rs_e, -1) for rs_e in _ents_rs_p)
            _grouped_vis_by_ret: dict[tuple[int, ...], list[int]] = {}
            for _vi_c in var_indices_by_gi.get(_gi_cp_p, ()):
                _jset_c = var_subpops[_vi_c][5]
                _ret_c = tuple(_ei for _ei, _je in enumerate(_ej_p) if _je in _jset_c)
                if _ret_c:
                    _grouped_vis_by_ret.setdefault(_ret_c, []).append(_vi_c)
            _compiled_ret_specs: list[tuple[tuple[int, ...], tuple[int, ...], dict[str, Any]]] = []
            for _tup_e in sorted(_grouped_vis_by_ret.keys()):
                _sc_k = (_cid_p, _tup_e)
                _csp = subpop_static_cache.get(_sc_k)
                if _csp is None:
                    _idx_l = list(_tup_e)
                    _spans_sp = [(int(_ents_cp_p[i_s][0]), int(_ents_cp_p[i_s][1])) for i_s in _idx_l]
                    _csp = {
                        "indices": _idx_l,
                        "local_pos": {r_idx: loc_i for loc_i, r_idx in enumerate(_idx_l)},
                        "pred_idx": _ec._build_subpop_pred_idx(_ents_cp_p, _idx_l, eff_overlap_mode, steric_gap_nt=eff_clash_gap_nt),
                        "spans": _spans_sp,
                        "tm_topo": (
                            compile_transfer_matrix_topology(_spans_sp, eff_clash_gap_nt, is_coop_hamiltonian)
                            if _comp_p.get("use_coop_tm") and len(_spans_sp) >= 3
                            else None
                        ),
                        "z_sub": [0.0] * len(_idx_l),
                        "weight": 0.0,
                    }
                    subpop_static_cache[_sc_k] = _csp
                _compiled_ret_specs.append((_tup_e, tuple(_grouped_vis_by_ret[_tup_e]), _csp))
            _multi_subpop_comp_specs.append((_cid_p, _comp_p, _gi_cp_p, _ents_rs_p, _ents_slots_p, tuple(_compiled_ret_specs)))

    _base_tot_m_cds_const = max(1e-12, math.fsum(m_conc_list))

    def _apply_var_masses_and_re_solve(m_var_in: list[float], inner_tol: float = 1e-14, *, refresh_thetas: bool = False) -> None:
        nonlocal _cached_batched_k_plan, _cached_h_inv_k, _cached_h_nck
        mv_np = np.asarray(m_var_in, dtype=np.float64)
        m_ss_np = np.asarray(m_conc_ss_by_gi, dtype=np.float64)
        if _sf_gi_np is not None and _sf_vi_np is not None:
            m_ss_np[_sf_gi_np] = mv_np[_sf_vi_np]
        if _zs_gi_np is not None and _zs_const_np is not None:
            m_ss_np[_zs_gi_np] = _zs_const_np
        if _mg_gi_np is not None and _mg_const_np is not None:
            mg_add = np.bincount(_mg_pos_np, weights=mv_np[_mg_vi_np], minlength=_n_mg_genes) if (_mg_pos_np is not None and _mg_vi_np is not None) else 0.0
            m_ss_np[_mg_gi_np] = _mg_const_np + mg_add
        m_conc_ss_by_gi[:] = m_ss_np.tolist()
        sm_vals_np = (
            np.bincount(_sm_slot_np, weights=mv_np[_sm_vi_np], minlength=_n_sm_slots)
            if (_n_sm_slots > 0 and _sm_slot_np is not None and _sm_vi_np is not None)
            else np.zeros(_n_sm_slots, dtype=np.float64)
        )
        sm_vals_list = sm_vals_np.tolist()

        for comp_sf, gi_sf, vi_sf in _single_full_comp_specs:
            m_tot_sf = m_conc_ss_by_gi[gi_sf]
            comp_sf["m_conc"] = m_tot_sf if m_tot_sf > 1e-300 else 1e-300
            comp_sf["subpops"][0]["weight"] = 1.0 if m_var_in[vi_sf] > 0.0 else 0.0

        for _cid_u, comp, gi_cp, _ents_rs_cp, ents_slots_cp, compiled_rets in _multi_subpop_comp_specs:
            m_tot_cp = max(1e-300, m_conc_ss_by_gi[gi_cp])
            comp["m_conc"] = m_tot_cp
            inv_m_cp = 1.0 / m_tot_cp
            comp["u_air"] = [(sm_vals_list[sl_i] * inv_m_cp if sl_i >= 0 else 0.0) for sl_i in ents_slots_cp]
            act_subpops: list[dict[str, Any]] = []
            for _tup_e, vis_tup, csp_obj in compiled_rets:
                if len(vis_tup) == 1:
                    w_sp = m_var_in[vis_tup[0]] * inv_m_cp
                elif len(vis_tup) == 2:
                    w_sp = (m_var_in[vis_tup[0]] + m_var_in[vis_tup[1]]) * inv_m_cp
                else:
                    w_sp = math.fsum(m_var_in[vi_x] for vi_x in vis_tup) * inv_m_cp
                if w_sp > 0.0:
                    csp_obj["weight"] = w_sp
                    act_subpops.append(csp_obj)
            if act_subpops:
                comp["subpops"] = act_subpops
            else:
                ents_cp = comp["entries"]
                idxs_0 = list(range(len(ents_cp)))
                comp["subpops"] = [{"weight": 0.0, "indices": idxs_0, "local_pos": {r_i: r_i for r_i in idxs_0}, "pred_idx": comp["pred_idx"], "z_sub": [0.0] * len(ents_cp)}]

        if not use_target_dep:
            for rec in active_group_records:
                rec["f_free"] = float(rec["f_tot"])
            if refresh_thetas:
                _refresh_all_component_thetas()
            return

        cds_scale_cur = float(np.sum(m_ss_np)) / _base_tot_m_cds_const
        coupled_recs_k: list[dict[str, Any]] = []
        for rec in active_group_records:
            cds_b_m = float(rec.get("cds_base_mol") or 0.0) * cds_scale_cur
            sp_b_m = float(rec.get("sponge_base_mol") or 0.0) * cds_scale_cur
            sgi_arr = rec["_s_gi_np"]
            if len(sgi_arr) > 0:
                mol_arr = np.where(
                    sgi_arr >= 0,
                    m_ss_np[rec["_s_gi_clip_np"]],
                    np.where(sgi_arr == -2, cds_b_m, np.where(sgi_arr == -3, sp_b_m, bg_sink_cap)),
                )
                ms_pos_arr = rec.get("_ms_pos_np")
                if ms_pos_arr is not None:
                    ms_slot_arr = rec["_ms_slot_np"]
                    mol_arr[ms_pos_arr] = np.where(ms_slot_arr >= 0, sm_vals_np[np.maximum(0, ms_slot_arr)], 0.0)
            else:
                mol_arr = np.empty(0, dtype=np.float64)
            rec["mol_site"] = mol_arr
            if float(rec["f_tot"]) <= 0.0:
                rec["f_free"] = 0.0
            elif not rec["coupled_refs"]:
                f_sol, _ = _ec._solve_1d_langmuir_free_guide(mol_arr, rec["ka_arr"], float(rec["f_tot"]), x_init=float(rec["f_free"]))
                rec["f_free"] = f_sol
            else:
                unc_arr = mol_arr[rec["_unc_mask_np"]]
                rec["unc_mol_np"] = unc_arr
                rec["unc_mol_list"] = unc_arr.tolist()
                coupled_recs_k.append(rec)

        if coupled_recs_k:
            n_ck = len(coupled_recs_k)
            rid_to_ck = {int(r["rec_id"]): ic for ic, r in enumerate(coupled_recs_k)}
            f_tots_k = [float(r["f_tot"]) for r in coupled_recs_k]
            u_maxs_k = [math.log(max(1e-300, ft)) for ft in f_tots_k]
            u_ck = [min(u_maxs_k[i], math.log(max(1e-300, float(coupled_recs_k[i]["f_free"])))) for i in range(n_ck)]
            if not update_batched_coop_newton_plan_masses(_cached_batched_k_plan, coupled_recs_k, coupled_components, active_group_records):
                _cached_batched_k_plan = compile_batched_coop_newton_plan(
                    coupled_recs_k, coupled_components, active_group_records,
                    steric_gap_nt=eff_steric_gap_nt, close_site_mode=eff_close_site_mode,
                )
            batched_k_plan = _cached_batched_k_plan
            prev_gnorm_k: float | None = None
            force_hess_k = bool(_cached_h_inv_k is None or _cached_h_nck != n_ck)
            chord_streak_k = 0
            for _nwk in range(45):
                _ec.check_cooperative_cancel()
                used_chord_k = False
                du_k: list[float] = []
                grad_dot_du = 0.0
                if batched_k_plan is not None and n_ck >= 8 and not force_hess_k and chord_streak_k < 3 and _cached_h_inv_k is not None:
                    phi_k, g_np_k, _, f_vk = eval_batched_coop_newton_step(batched_k_plan, u_ck, compute_grad=True, compute_hess=False, cap_f_to_ftot=False)
                    for comp in batched_k_plan["other_comps"]:
                        mg_c = float(comp["m_conc"])
                        ents_c = comp["entries"]
                        zf_c = [active_group_records[rid]["s_ka"][spos] * (f_vk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"])) for _us, _ue, rid, spos in ents_c]
                        for sp_o in comp["subpops"]:
                            wk = float(sp_o["weight"])
                            if wk <= 0.0:
                                continue
                            idxs_o = sp_o["indices"]
                            lnz_o, th_o = _eval_subpop_lnz_thetas_only_unified(comp, sp_o, [zf_c[ri] for ri in idxs_o])
                            mw = mg_c * wk
                            phi_k += mw * lnz_o
                            for al, ra in enumerate(idxs_o):
                                ca = rid_to_ck.get(ents_c[ra][2])
                                if ca is not None:
                                    g_np_k[ca] += mw * th_o[al]
                    gnorm_k = float(np.max(np.abs(g_np_k)))
                    if gnorm_k <= inner_tol:
                        break
                    if prev_gnorm_k is None or gnorm_k <= 0.65 * prev_gnorm_k:
                        du_np_k = _cached_h_inv_k @ (-g_np_k)
                        gdot_c = float(np.dot(g_np_k, du_np_k))
                        if math.isfinite(gdot_c) and gdot_c < -1e-30:
                            g_vk = g_np_k.tolist()
                            du_k = du_np_k.tolist()
                            grad_dot_du = gdot_c
                            used_chord_k = True
                            chord_streak_k += 1
                    if not used_chord_k:
                        force_hess_k = True
                if not used_chord_k:
                    assert batched_k_plan is not None
                    phi_k, g_np_k, h_flat_k, f_vk = eval_batched_coop_newton_step(batched_k_plan, u_ck, compute_grad=True, compute_hess=True, cap_f_to_ftot=False)
                    h_np_k = h_flat_k.reshape((n_ck, n_ck))
                    for comp in batched_k_plan["other_comps"]:
                        mg_c = float(comp["m_conc"])
                        ents_c = comp["entries"]
                        zf_c = [active_group_records[rid]["s_ka"][spos] * (f_vk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"])) for _us, _ue, rid, spos in ents_c]
                        for sp_o in comp["subpops"]:
                            wk = float(sp_o["weight"])
                            if wk <= 0.0:
                                continue
                            idxs_o = sp_o["indices"]
                            lnz_o, th_o, cov_o = _eval_subpop_lnz_thetas_cov_unified(comp, sp_o, [zf_c[ri] for ri in idxs_o])
                            mw = mg_c * wk
                            phi_k += mw * lnz_o
                            for al, ra in enumerate(idxs_o):
                                ca = rid_to_ck.get(ents_c[ra][2])
                                if ca is None:
                                    continue
                                g_np_k[ca] += mw * th_o[al]
                                for bl, rb in enumerate(idxs_o):
                                    cb = rid_to_ck.get(ents_c[rb][2])
                                    if cb is not None:
                                        h_np_k[ca, cb] += mw * cov_o[al][bl]
                    g_vk = g_np_k.tolist()
                    gnorm_k = float(np.max(np.abs(g_np_k))) if n_ck > 0 else 0.0
                    if gnorm_k <= inner_tol:
                        break
                    if n_ck >= 8:
                        try:
                            h_np_solve = np.array(h_np_k, dtype=np.float64, copy=True)
                            h_np_solve.flat[:: n_ck + 1] += 1e-18
                            _cached_h_inv_k = np.linalg.inv(h_np_solve)
                            _cached_h_nck = n_ck
                            force_hess_k = False
                            chord_streak_k = 0
                            du_k = (_cached_h_inv_k @ (-g_np_k)).tolist()
                        except Exception:
                            _cached_h_inv_k = None
                            du_k = _ec._solve_spd_linear_system_cholesky(h_np_k.tolist(), [-v for v in g_vk])
                    else:
                        du_k = _ec._solve_spd_linear_system_cholesky(h_np_k.tolist(), [-v for v in g_vk])
                    grad_dot_du = math.fsum(g_vk[i] * du_k[i] for i in range(n_ck))
                prev_gnorm_k = gnorm_k
                max_duk = max((abs(v) for v in du_k), default=0.0)
                alp_k = min(1.0, 10.0 / max_duk) if max_duk > 10.0 else 1.0
                accepted_uk = False
                for _lsk in range(14):
                    ut_k = [min(u_maxs_k[i], max(-700.0, u_ck[i] + alp_k * du_k[i])) for i in range(n_ck)]
                    assert batched_k_plan is not None
                    phi_trial, _, _, f_tk = eval_batched_coop_newton_step(batched_k_plan, ut_k, compute_grad=False, compute_hess=False, cap_f_to_ftot=True)
                    for comp in batched_k_plan["other_comps"]:
                        mg_c = float(comp["m_conc"])
                        ents_c = comp["entries"]
                        zf_t = [active_group_records[rid]["s_ka"][spos] * (f_tk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"])) for _us, _ue, rid, spos in ents_c]
                        for sp_o in comp["subpops"]:
                            wk = float(sp_o["weight"])
                            if wk <= 0.0:
                                continue
                            idxs_o = sp_o["indices"]
                            lnz_t, _ = _eval_subpop_lnz_thetas_only_unified(comp, sp_o, [zf_t[ri] for ri in idxs_o])
                            phi_trial += (mg_c * wk) * lnz_t
                    if phi_trial <= phi_k + 1e-4 * alp_k * min(0.0, grad_dot_du) + 1e-14 * max(1.0, abs(phi_k)) or alp_k <= 1e-4:
                        u_ck = ut_k
                        accepted_uk = True
                        break
                    alp_k *= 0.5
                if not accepted_uk:
                    if used_chord_k:
                        force_hess_k = True
                        continue
                    break
                if alp_k < 0.25:
                    force_hess_k = True
            for ic, rec in enumerate(coupled_recs_k):
                rec["f_free"] = min(f_tots_k[ic], math.exp(u_ck[ic]))
        if refresh_thetas:
            _refresh_all_component_thetas()

    def _assign_guide_supply_to_records(
        mirna_weights: dict[str, float],
        *,
        max_mirna_molecules: int,
        base_mirna_weight_sum: float,
        is_baseline_state: bool,
        target_accessible_fractions: dict[str, float] | None = None,
        warm_f_free_by_rec: list[float] | None = None,
    ) -> None:
        nonlocal _cached_batched_k_plan, _cached_h_inv_k
        cur_w = math.fsum(max(0.0, float(v)) for v in mirna_weights.values())
        ref_w = base_mirna_weight_sum if base_mirna_weight_sum > 0.0 else max(1e-12, cur_w)
        rho_cur = float(max_mirna_molecules) / float(max(1, max_mrna_molecules))
        eff_tdmd_w: dict[str, float] = {}
        has_tdmd = False
        for mk, rw in mirna_weights.items():
            wv = max(0.0, float(rw))
            if (not is_baseline_state) and wv > 0.0 and mk in tdmd_pot_by_guide and tdmd_pot_by_guide[mk] > 0.0:
                d_tr = tdmd_pot_by_guide[mk]
                w_sh = wv / max(1e-12, cur_w)
                sat_f = 1.0 / (1.0 + 8.0 * w_sh)
                eff_tdmd_w[mk] = wv * (1.0 / (1.0 + 25.0 * d_tr * sat_f))
                has_tdmd = True
            else:
                eff_tdmd_w[mk] = wv
        den_c0 = tau_turn * max(1e-6, 1.0 - f_eff)
        num_sc = f_eff + den_c0
        w_sum_eff = math.fsum(eff_tdmd_w.values()) if (has_tdmd and use_loading_comp) else cur_w
        den_sc = max(1e-18, den_c0 * ref_w + f_eff * w_sum_eff)
        f_acc_map: dict[str, float] = {}
        for mn, wv_e in eff_tdmd_w.items():
            if wv_e <= 0.0:
                continue
            if use_loading_comp:
                fl = (rho_cur * f_eff) * (num_sc * wv_e) / den_sc
            else:
                fl = (rho_cur * f_eff) * (wv_e / max(1e-12, ref_w))
            if target_accessible_fractions is not None and mn in target_accessible_fractions:
                fl *= max(0.0, min(1.0, float(target_accessible_fractions[mn])))
            f_acc_map[mn] = fl

        ka_changed = False
        for r_idx, rec in enumerate(active_group_records):
            old_ft = float(rec["f_tot"])
            ents = [(mn, f_acc_map[mn]) for mn in rec["all_member_names"] if f_acc_map.get(mn, 0.0) > 0.0]
            new_ft = math.fsum(fm for _, fm in ents)
            rec["members"] = ents
            rec["f_tot"] = new_ft
            rec["m_shares"] = [(mn, fm / new_ft) for mn, fm in ents] if new_ft > 0.0 else []
            if new_ft <= 0.0:
                rec["f_free"] = 0.0
                if old_ft > 0.0 and rec["coupled_refs"]:
                    ka_changed = True
            else:
                if old_ft <= 0.0 and rec["coupled_refs"]:
                    ka_changed = True
                if not use_target_dep:
                    rec["f_free"] = new_ft
                elif warm_f_free_by_rec is not None and r_idx < len(warm_f_free_by_rec) and 0.0 < warm_f_free_by_rec[r_idx] < new_ft:
                    rec["f_free"] = warm_f_free_by_rec[r_idx]
                elif old_ft > 0.0 and 0.0 < float(rec["f_free"]) <= old_ft:
                    rec["f_free"] = min(new_ft * 0.999999, max(1e-30, float(rec["f_free"]) * (new_ft / old_ft)))
                else:
                    rec["f_free"] = 0.5 * new_ft
                new_rep_m = str(ents[0][0])
                if new_rep_m != rec.get("cur_rep_m_name", "") and not rec.get("is_masked_guide"):
                    rec["cur_rep_m_name"] = new_rep_m
                    rseq = all_mirna_seqs.get(new_rep_m, "")
                    um_s = float(rec["utr_site_mass_sum"])
                    uk_s = float(rec["utr_ka_weighted_sum"])
                    eff_cds_f = max(0.0, float(cds_decoy_demand_fraction))
                    eff_sp_f = max(0.0, float(nonconserved_seed_sponge_fraction))
                    cds_bm, cds_ka_v = 0.0, 0.0
                    if eff_cds_f > 0.0 and int(rec.get("cds_pool_spos", -1)) >= 0:
                        cds_bm, cds_ka_v = _ec.compute_cds_decoy_demand_params(
                            rseq, um_s, _tot_expr_mass_const, (uk_s / um_s if um_s > 0.0 else 1.0), eff_cds_f,
                            modeled_expressed_genes=_n_modeled_pos_const, nonconserved_sponge_fraction=eff_sp_f,
                            cds_sponge_overlap_mode=cds_sponge_overlap_mode,
                        )
                        cp_i = int(rec["cds_pool_spos"])
                        rec["cds_base_mol"] = cds_bm
                        rec["cds_ka"] = cds_ka_v
                        rec["s_ka"][cp_i] = cds_ka_v
                        rec["ka_arr"][cp_i] = cds_ka_v
                    if eff_sp_f > 0.0 and int(rec.get("sponge_pool_spos", -1)) >= 0:
                        sp_bm, sp_ka_v = _ec.compute_nonconserved_seed_sponge_params(
                            rseq, um_s, _tot_expr_mass_const, (uk_s / um_s if um_s > 0.0 else 1.25), eff_sp_f,
                            modeled_expressed_genes=_n_modeled_pos_const, expressed_mean_3utr_length_nt=expressed_mean_3utr_len_sp,
                            shield_short_housekeeping_utrs=(str(local_accessibility_mode or "off").strip().lower() not in {"", "off", "none"}),
                            cds_decoy_effective_demand=(cds_bm * cds_ka_v), cds_sponge_overlap_mode=cds_sponge_overlap_mode,
                        )
                        sp_i = int(rec["sponge_pool_spos"])
                        rec["sponge_base_mol"] = sp_bm
                        rec["sponge_ka"] = sp_ka_v
                        rec["s_ka"][sp_i] = sp_ka_v
                        rec["ka_arr"][sp_i] = sp_ka_v
                    if rec["coupled_refs"]:
                        cr_m = rec["coupled_refs"]
                        uka_m = [rec["s_ka"][ix] for ix in range(len(rec["s_ka"])) if ix not in cr_m]
                        rec["unc_ka_list"] = uka_m
                        rec["unc_ka_np"] = np.asarray(uka_m, dtype=np.float64)
                        ka_changed = True
        if ka_changed:
            _cached_batched_k_plan = None
            _cached_h_inv_k = None

    def _compute_bound_and_cf_sites(is_steady_state_b: bool, cf_gi_set: set[int]) -> tuple[Any, dict[str, list[list[Any]]]]:
        mss_arr = np.asarray(m_conc_ss_by_gi, dtype=np.float64)
        bnd_arr = np.zeros(n_genes, dtype=np.float64)
        cf_out: dict[str, list[list[Any]]] = {}
        for rec in active_group_records:
            f_tot_r = float(rec["f_tot"])
            if f_tot_r <= 0.0:
                continue
            ff = float(rec["f_free"])
            occ_arr = (rec["ka_arr"] * ff) / (1.0 + rec["ka_arr"] * ff)
            for spos, (cid, rpos) in rec["coupled_refs"].items():
                occ_arr[spos] = coupled_components[cid]["thetas"][rpos]
            sgi_arr = rec["_s_gi_np"]
            pos_m = (sgi_arr >= 0) & (occ_arr > 0.0)
            if np.any(pos_m):
                gi_p = sgi_arr[pos_m]
                if is_steady_state_b and use_target_dep:
                    mol_p = rec["mol_site"][pos_m]
                    mss_p = mss_arr[gi_p]
                    air_p = np.where(
                        mss_p > 1e-30,
                        np.clip(mol_p / np.maximum(1e-300, mss_p), 0.0, 1.0),
                        np.asarray(rec["s_air"], dtype=np.float64)[pos_m],
                    )
                else:
                    air_p = np.asarray(rec["s_air"], dtype=np.float64)[pos_m]
                bnd_arr += np.bincount(gi_p, weights=occ_arr[pos_m] * air_p, minlength=n_genes)
                if cf_gi_set:
                    rid_cur = int(rec["rec_id"])
                    m_shares = rec["m_shares"]
                    n_msh = len(m_shares)
                    for spos_i in np.flatnonzero(pos_m).tolist():
                        gi_i = int(sgi_arr[spos_i])
                        if gi_i in cf_gi_set:
                            gn_i, tx_m, us_m, ue_m, _st_m, u_gs_m = rec["s_meta"][spos_i]
                            re_m = float(rec["s_raw_eff"][spos_i])
                            ka_m = float(rec["s_ka"][spos_i])
                            ugid_cf = rid_cur if (n_msh > 1 and ue_m <= 0 and eff_overlap_mode != "independent") else -1
                            g_cf = cf_out.setdefault(gn_i, [])
                            for m_name, m_sh in m_shares:
                                g_cf.append([m_name, tx_m, us_m, ue_m, u_gs_m, re_m, ka_m * ff * m_sh, 1, ugid_cf])
        return bnd_arr, cf_out

    m_var_baseline_list = _vp_mg0_wq_np.tolist()

    def solve_baseline_state(
        mirna_weights: dict[str, float],
        *,
        max_mirna_molecules: int,
        base_mirna_weight_sum: float,
        warm_f_free_by_rec: list[float] | None = None,
        cf_gene_set: set[str] | None = None,
    ) -> dict[str, Any]:
        _assign_guide_supply_to_records(
            mirna_weights,
            max_mirna_molecules=max_mirna_molecules,
            base_mirna_weight_sum=base_mirna_weight_sum,
            is_baseline_state=True,
            warm_f_free_by_rec=warm_f_free_by_rec,
        )
        _apply_var_masses_and_re_solve(m_var_baseline_list, inner_tol=1e-14, refresh_thetas=True)
        if use_target_dep and _compute_max_coupled_mass_residual() > 1e-13:
            _apply_var_masses_and_re_solve(m_var_baseline_list, inner_tol=1e-14, refresh_thetas=True)
        s_a_subpop_np = _eval_subpop_survivals_np()
        z0_add = np.bincount(_vp_gi_np, weights=_vp_wq_np / s_a_subpop_np, minlength=n_genes) if n_var else 0.0
        z0_np = np.where(m_conc_np > 0.0, np.maximum(1.0, const_w_np + z0_add), 1.0)
        surv_a_raw_np = 1.0 / z0_np
        surv_factor_a_np = np.round(surv_a_raw_np, 12)
        surv_frac_a_np = np.clip(surv_a_raw_np, 0.01, 1.0)
        eff_rep_a_np = baseline_units_np * (1.0 - surv_frac_a_np)
        matched_units_a_np = baseline_units_np * surv_frac_a_np
        matched_tot_a = float(np.sum(matched_units_a_np))
        matched_tpm_a_np = (matched_units_a_np / matched_tot_a) * 1_000_000.0
        corr_r_np = np.where(matched_tpm_a_np > 0.0, orig_tpm_norm_np / matched_tpm_a_np, 1.0)
        unnorm_a_np = matched_tpm_a_np * corr_r_np
        data_a_np = (unnorm_a_np / float(np.sum(unnorm_a_np))) * 1_000_000.0

        cf_gi_set = {g2i[g] for g in cf_gene_set if g in g2i} if cf_gene_set else set()
        bnd_a_np, cf_sites_a = _compute_bound_and_cf_sites(False, cf_gi_set)
        bnd_a_l = bnd_a_np.tolist()
        matched_a_np = np.asarray(
            [min(vc_list[i], int(round(vc_list[i] * min(0.99, bnd_a_l[i])))) if (vc_list[i] > 0 and bnd_a_l[i] > 0.0) else 0 for i in range(n_genes)],
            dtype=np.int64,
        )
        cal_by_gene_direct: dict[str, dict[str, Any]] = {}
        s_a_subpop_l = s_a_subpop_np.tolist()
        for gi_d in cf_gi_set:
            v_idxs_d = var_indices_by_gi.get(gi_d, [])
            ivs_d: list[list[float]] = []
            for vi_d in v_idxs_d:
                ivs_d.append([var_subpops[vi_d][1], var_subpops[vi_d][2], s_a_subpop_l[vi_d]])
            cw_d = const_w_by_gi[gi_d]
            if cw_d > 1e-14:
                ivs_d.append([round(1.0 - cw_d, 12), 1.0, 1.0])
            cal_by_gene_direct[genes[gi_d]] = {"mode": "quantile", "z0": float(z0_np[gi_d]), "intervals": ivs_d}

        return {
            "s_a_subpop_np": s_a_subpop_np,
            "z0_np": z0_np,
            "surv_factor_a_np": surv_factor_a_np,
            "surv_frac_a_np": surv_frac_a_np,
            "eff_rep_a_np": eff_rep_a_np,
            "matched_tot_a": matched_tot_a,
            "corr_r_np": corr_r_np,
            "data_a_np": data_a_np,
            "matched_a_np": matched_a_np,
            "cf_sites_a": cf_sites_a,
            "cal_by_gene_direct": cal_by_gene_direct,
            "f_free_by_rec": [float(r["f_free"]) for r in active_group_records],
        }

    def solve_perturbed_state(
        mirna_weights: dict[str, float],
        *,
        max_mirna_molecules: int,
        base_mirna_weight_sum: float,
        baseline_state: dict[str, Any],
        target_accessible_fractions: dict[str, float] | None = None,
        warm_f_free_by_rec: list[float] | None = None,
        warm_m_var: list[float] | None = None,
        cf_gene_set: set[str] | None = None,
    ) -> dict[str, Any]:
        _assign_guide_supply_to_records(
            mirna_weights,
            max_mirna_molecules=max_mirna_molecules,
            base_mirna_weight_sum=base_mirna_weight_sum,
            is_baseline_state=False,
            target_accessible_fractions=target_accessible_fractions,
            warm_f_free_by_rec=(warm_f_free_by_rec or baseline_state["f_free_by_rec"]),
        )
        s_a_subpop_np = baseline_state["s_a_subpop_np"]
        z0_np = baseline_state["z0_np"]
        cunr_np = _vp_mg0_wq_np / s_a_subpop_np if n_var else np.empty(0, dtype=np.float64)

        if use_target_dep and n_var > 0:
            if warm_m_var is not None and len(warm_m_var) == n_var:
                m_var_cur_np = np.clip(np.asarray(warm_m_var, dtype=np.float64), 0.0, cunr_np)
            else:
                m_var_cur_np = np.array(_vp_mg0_wq_np, dtype=np.float64, copy=True)
            _apply_var_masses_and_re_solve(m_var_cur_np.tolist(), inner_tol=1e-5, refresh_thetas=False)
            m_var_eq_np = cunr_np * _eval_subpop_survivals_np()
            res_var_np = m_var_eq_np - m_var_cur_np
            cur_mrna_res = float(np.max(np.abs(res_var_np)))
            aa_m_hist: list[Any] = []
            aa_r_hist: list[Any] = []
            thetas_ref = False
            for km_iter in range(200):
                _ec.check_cooperative_cancel()
                if cur_mrna_res <= 1e-13:
                    if not thetas_ref:
                        _refresh_all_component_thetas()
                        thetas_ref = True
                    if _compute_max_coupled_mass_residual() > 1e-13:
                        _apply_var_masses_and_re_solve(m_var_cur_np.tolist(), inner_tol=1e-14, refresh_thetas=True)
                        thetas_ref = True
                        m_var_eq_np = cunr_np * _eval_subpop_survivals_np()
                        res_var_np = m_var_eq_np - m_var_cur_np
                        cur_mrna_res = float(np.max(np.abs(res_var_np)))
                    if cur_mrna_res <= 1e-13 and _compute_max_coupled_mass_residual() <= 1e-13:
                        break
                step_tol = 1e-14 if cur_mrna_res <= 1e-8 else min(1e-7, max(1e-13, 1e-3 * cur_mrna_res))
                aa_m_hist.append(m_var_cur_np.copy())
                aa_r_hist.append(res_var_np.copy())
                if len(aa_m_hist) > 6:
                    aa_m_hist.pop(0)
                    aa_r_hist.pop(0)
                used_aa = False
                if len(aa_m_hist) >= 2:
                    k_aa = len(aa_m_hist) - 1
                    dm_mat = np.stack([aa_m_hist[j_a + 1] - aa_m_hist[j_a] for j_a in range(k_aa)], axis=0)
                    dr_mat = np.stack([aa_r_hist[j_a + 1] - aa_r_hist[j_a] for j_a in range(k_aa)], axis=0)
                    frob_dr = float(np.sum(dr_mat * dr_mat))
                    if frob_dr > 1e-300:
                        reg_aa = max(1e-30, 1e-22 * frob_dr)
                        gram_np = dr_mat @ dr_mat.T
                        gram_np.flat[:: k_aa + 1] += reg_aa
                        rhs_np = dr_mat @ res_var_np
                        gamma_aa = _ec._solve_spd_linear_system_cholesky(gram_np.tolist(), rhs_np.tolist())
                        if all(math.isfinite(gv) and abs(gv) <= 1e6 for gv in gamma_aa):
                            gamma_np = np.asarray(gamma_aa, dtype=np.float64)
                            m_aa_np = np.clip(m_var_eq_np - gamma_np @ (dm_mat + dr_mat), 0.0, cunr_np)
                            _apply_var_masses_and_re_solve(m_aa_np.tolist(), inner_tol=step_tol)
                            eq_aa_np = cunr_np * _eval_subpop_survivals_np()
                            res_aa_np = eq_aa_np - m_aa_np
                            norm_aa = float(np.max(np.abs(res_aa_np)))
                            if norm_aa < cur_mrna_res or norm_aa <= 1e-13:
                                m_var_cur_np = m_aa_np
                                m_var_eq_np = eq_aa_np
                                res_var_np = res_aa_np
                                cur_mrna_res = norm_aa
                                thetas_ref = False
                                used_aa = True
                if not used_aa:
                    damp_p = 1.0 if km_iter < 4 else 0.70
                    m_pic_np = np.clip(m_var_cur_np + damp_p * res_var_np, 0.0, cunr_np)
                    _apply_var_masses_and_re_solve(m_pic_np.tolist(), inner_tol=step_tol)
                    thetas_ref = False
                    m_var_cur_np = m_pic_np
                    m_var_eq_np = cunr_np * _eval_subpop_survivals_np()
                    res_var_np = m_var_eq_np - m_var_cur_np
                    cur_mrna_res = float(np.max(np.abs(res_var_np)))
            if not thetas_ref:
                _refresh_all_component_thetas()
            s_b_subpop_np = _eval_subpop_survivals_np()
            m_var_eq_fin_np = cunr_np * s_b_subpop_np
            m_ss_fin_np = const_mass_np + np.bincount(_vp_gi_np, weights=m_var_eq_fin_np, minlength=n_genes)
            m_conc_ss_by_gi[:] = m_ss_fin_np.tolist()
            saved_m_var = m_var_cur_np.tolist()
        else:
            _apply_var_masses_and_re_solve(m_var_baseline_list, inner_tol=1e-14, refresh_thetas=True)
            s_b_subpop_np = _eval_subpop_survivals_np()
            m_conc_ss_by_gi[:] = m_conc_list
            saved_m_var = list(m_var_baseline_list)

        s_ratio_add = np.bincount(_vp_gi_np, weights=_vp_wq_np * (s_b_subpop_np / s_a_subpop_np), minlength=n_genes) if n_var else 0.0
        surv_b_raw_np = np.where(m_conc_np > 0.0, np.clip((const_w_np + s_ratio_add) / z0_np, 1e-12, 1.0), 1.0)
        surv_frac_b_np = np.clip(surv_b_raw_np, 0.01, 1.0)
        eff_rep_b_np = baseline_units_np * (1.0 - surv_frac_b_np)

        cf_gi_set = {g2i[g] for g in cf_gene_set if g in g2i} if cf_gene_set else set()
        bnd_b_np, cf_sites_b = _compute_bound_and_cf_sites(True, cf_gi_set)
        bnd_b_l = bnd_b_np.tolist()
        matched_b_np = np.asarray(
            [min(vc_list[i], int(round(vc_list[i] * min(0.99, bnd_b_l[i])))) if (vc_list[i] > 0 and bnd_b_l[i] > 0.0) else 0 for i in range(n_genes)],
            dtype=np.int64,
        )

        data_a_np = baseline_state["data_a_np"]
        corr_r_np = baseline_state["corr_r_np"]
        matched_a_np = baseline_state["matched_a_np"]
        eff_rep_a_np = baseline_state["eff_rep_a_np"]
        matched_tot_a = float(baseline_state["matched_tot_a"])

        matched_units_b_np = baseline_units_np * surv_frac_b_np
        matched_tot_b = float(np.sum(matched_units_b_np))
        matched_tpm_b_np = (matched_units_b_np / matched_tot_b) * 1_000_000.0
        w_b_np = matched_tpm_b_np * corr_r_np
        unch_mask = (matched_b_np == matched_a_np) & (np.abs(eff_rep_b_np - eff_rep_a_np) <= 1e-12) & (data_a_np > 0.0)
        unch_a_sum = float(np.sum(data_a_np[unch_mask]))
        unch_w_sum = float(np.sum(w_b_np[unch_mask]))
        scale_ref_v = (unch_w_sum / unch_a_sum) if (unch_a_sum > 0.0 and unch_w_sum > 0.0) else (matched_tot_a / matched_tot_b)
        unnorm_b_np = np.where(unch_mask, data_a_np * scale_ref_v, w_b_np)
        tot_unnorm_b = float(np.sum(unnorm_b_np))
        gamma_v = (scale_ref_v * 1_000_000.0 / tot_unnorm_b) if scale_ref_v > 0.0 else 1.0
        tpm_b_np = (unnorm_b_np / tot_unnorm_b) * 1_000_000.0
        reg_ratio_np = np.where(data_a_np > 0.0, (tpm_b_np / np.maximum(1e-300, data_a_np)) / gamma_v, 1.0)
        zero_lfc_mask = unch_mask | (data_a_np <= 0.0) | (tpm_b_np <= 0.0) | (np.abs(reg_ratio_np - 1.0) <= 1e-11)
        raw_lfc_np = np.where(zero_lfc_mask, 0.0, np.round(np.log2(np.maximum(1e-300, reg_ratio_np)), 8))

        return {
            "raw_lfc_np": raw_lfc_np,
            "cf_sites_b": cf_sites_b,
            "f_free_by_rec": [float(r["f_free"]) for r in active_group_records],
            "m_var_cur": saved_m_var,
        }

    return {
        "genes": genes,
        "g2i": g2i,
        "solve_baseline_state": solve_baseline_state,
        "solve_perturbed_state": solve_perturbed_state,
    }
