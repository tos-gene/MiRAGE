"""Interval LP, 1D coupled Krawczyk bounds, shared 3'UTR isoform enclosures & counterfactual channel attribution."""
from __future__ import annotations

from collections import Counter
import math
from typing import Any
from mirage_core._runtime import engine_proxy as _ec
from mirage_core.biophysics import (
    COOPERATIVE_CLOSE_SITE_MODES,
    COOP_CATALYTIC_BURST_BOLTZMANN,
    COOP_CATALYTIC_BURST_PROXIMATE,
    compile_transfer_matrix_topology,
    cooperative_boltzmann_factor,
    eval_cooperative_transfer_matrix,
    eval_cooperative_transfer_matrix_with_adjacent_pairs,
    resolve_effective_steric_clash_gap_nt,
    resolve_interaction_horizon_nt,
)
from mirage_core.equilibrium import woodbury_rank1_free_guide_shift
from mirage_core.types_and_constants import (
    DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES,
)

__all__ = [
    '_build_component_isoform_subpopulations',
    '_build_dispersed_gene_subpopulations',
    '_build_subpop_pred_idx',
    '_compute_component_frechet_width',
    '_eval_fractional_clique_box_bounds',
    '_eval_subpop_survival_and_thetas_from_activities',
    '_eval_subpop_survival_interval_from_activity_box',
    '_evaluate_1d_coupled_2site_isoform_bounds',
    '_evaluate_1d_coupled_kinetic_2site_krawczyk_bounds',
    '_index_serialized_cf_entries',
    '_interval_mul_pair',
    '_invert_small_dense_matrix',
    '_refine_isoform_bounds_via_woodbury_snap',
    '_solve_dense_linear_system_pivoted',
    '_solve_general_linear_system',
    '_solve_lp_equalities_nonneg_simplex',
    'evaluate_gene_counterfactual_channels',
    'evaluate_shared_isoform_lfc_bounds',
    'evaluate_tandem_apa_threshold_sweep_bounds',
]

def _eval_subpop_survival_and_thetas_from_activities(
    activity_items: list[tuple[str, int, int, float, float, int, bool]],
    *,
    overlap_mode: str = "competitive",
    steric_gap_nt: int = 0,
    survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    close_site_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    collapse_tx_bucket: bool = False,
) -> tuple[float, list[float]]:
    """Evaluate exact Boltzmann occupancies & transcript-subpopulation survival from non-negative binding activities `z_i`.

    Each item in `activity_items` is `(tx_m, us_c, ue_c, raw_e, val_v, unpos_group_id, is_activity_flag)`:
      - When `is_activity_flag` is True (`ent[7] >= 1`), `val_v = K_a * f_free_m >= 0` is a binding activity.
        * Under `multiplicative_destabilization`, expected survival over exclusive 1D interval configurations is
          evaluated directly from the partition-function ratio `Z_C(z * (1 - alpha)) / Z_C(z)` (exact `1 - sum_m alpha_m * theta_m`
          on shared coordinates, zero split-guide artifact!).
        * Under `proximate_cooperative`, joint occupancy `P(I_a=1, I_b=1) = max(0, theta_a * theta_b + Cov(I_a, I_b))`
          is evaluated from the exact Boltzmann covariance matrix (`0` for mutually exclusive sites).
        * Under `steady_state_kinetic_rate`, steady-state first-order survival `1 / (1 + sum_i (2^{e_i} - 1) * theta_i)` is used.
      - Legacy entries with `is_activity_flag == False` (`ent[7] == 0`) treat `val_v` directly as marginal occupancy `theta_i`.
    """
    n_it = len(activity_items)
    if n_it == 0:
        return 1.0, []
    if n_it == 1:
        _tx0, _us0, ue0, raw_e0, val_v0, ugid0, is_act0 = activity_items[0]
        if not is_act0:
            th0 = max(0.0, min(1.0, val_v0))
        elif overlap_mode == "independent" or (ue0 <= 0 and ugid0 < 0):
            th0 = val_v0 / (1.0 + val_v0)
        else:
            z0 = max(0.0, val_v0)
            th0 = z0 / (1.0 + z0)
        eff0 = min(4.5, max(0.0, float(raw_e0)))
        if survival_formula == "multiplicative_destabilization":
            prod0 = max(0.0, 1.0 - (1.0 - math.pow(2.0, -eff0)) * th0) if th0 > 0.0 else 1.0
            return max(math.pow(2.0, -4.5), min(1.0, prod0)), [th0]
        if survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}:
            r0 = ((math.pow(2.0, eff0) - 1.0) * th0) if th0 > 0.0 else 0.0
            return max(math.pow(2.0, -4.5), min(1.0, 1.0 / (1.0 + max(0.0, r0)))), [th0]
        l0 = (th0 * float(raw_e0)) if th0 > 0.0 else 0.0
        return math.pow(2.0, -min(4.5, max(0.0, l0))), [th0]

    thetas_out = [0.0] * n_it
    need_cov = close_site_mode in {"proximate_cooperative", "boltzmann_cooperative", "boltzmann_cooperative_13nt"} and n_it >= 2
    need_mult = survival_formula == "multiplicative_destabilization"
    alphas = (
        [
            1.0 - math.pow(2.0, -min(4.5, max(0.0, float(it[3]))))
            for it in activity_items
        ]
        if need_mult
        else []
    )
    mult_comp_prod = 1.0
    # Store intra-component joint occupancy overrides `(idx_a, idx_b) -> theta_ab` when two items belong to the same coupled component
    joint_occ_override: dict[tuple[int, int], float] = {}

    if overlap_mode == "independent":
        for idx_i, (_tx_m, _us_c, _ue_c, _re_i, val_v, _ugid, is_act) in enumerate(activity_items):
            th_i = (val_v / (1.0 + val_v)) if is_act else max(0.0, min(1.0, val_v))
            thetas_out[idx_i] = th_i
            if need_mult and th_i > 0.0:
                mult_comp_prod *= max(0.0, 1.0 - alphas[idx_i] * th_i)
    else:
        # Unpositioned sites (`ue_c <= 0`) with `is_act == True` share capacity only within identical `unpos_group_id >= 0`
        unpos_groups: dict[int, list[int]] = {}
        pos_by_tx: dict[str, list[int]] = {}
        for idx_i, (tx_m, _us_c, ue_c, _re_i, val_v, ugid, is_act) in enumerate(activity_items):
            if not is_act:
                th_i = max(0.0, min(1.0, val_v))
                thetas_out[idx_i] = th_i
                if need_mult and th_i > 0.0:
                    mult_comp_prod *= max(0.0, 1.0 - alphas[idx_i] * th_i)
            elif ue_c <= 0:
                if ugid >= 0:
                    unpos_groups.setdefault(ugid, []).append(idx_i)
                else:
                    th_i = val_v / (1.0 + val_v)
                    thetas_out[idx_i] = th_i
                    if need_mult and th_i > 0.0:
                        mult_comp_prod *= max(0.0, 1.0 - alphas[idx_i] * th_i)
            else:
                tx_b = "" if collapse_tx_bucket else (tx_m.split(".", 1)[0] if tx_m else "")
                pos_by_tx.setdefault(tx_b, []).append(idx_i)

        for _ugid, idx_list_u in unpos_groups.items():
            z_sum_u = math.fsum(max(0.0, activity_items[ii][4]) for ii in idx_list_u)
            denom_u = 1.0 + z_sum_u
            loss_u = 0.0
            for ii in idx_list_u:
                th_u = max(0.0, activity_items[ii][4]) / denom_u
                thetas_out[ii] = th_u
                if need_mult:
                    loss_u += alphas[ii] * th_u
            if need_mult and loss_u > 0.0:
                mult_comp_prod *= max(0.0, 1.0 - min(1.0, loss_u))
            if need_cov and len(idx_list_u) >= 2:
                for a_pos in range(len(idx_list_u)):
                    for b_pos in range(a_pos + 1, len(idx_list_u)):
                        ia, ib = idx_list_u[a_pos], idx_list_u[b_pos]
                        joint_occ_override[(min(ia, ib), max(ia, ib))] = 0.0

        non_empty_tx = [tk for tk in pos_by_tx if tk]
        if len(non_empty_tx) == 1 and "" in pos_by_tx:
            pos_by_tx[non_empty_tx[0]].extend(pos_by_tx.pop(""))

        for _tx_b, tx_idxs in pos_by_tx.items():
            if overlap_mode == "exact_coordinate_only":
                by_coord: dict[tuple[int, int], list[int]] = {}
                for ii in tx_idxs:
                    by_coord.setdefault((activity_items[ii][1], activity_items[ii][2]), []).append(ii)
                for _ck, c_idxs in by_coord.items():
                    z_sum_c = math.fsum(max(0.0, activity_items[ii][4]) for ii in c_idxs)
                    denom_c = 1.0 + z_sum_c
                    loss_c = 0.0
                    for ii in c_idxs:
                        th_c = max(0.0, activity_items[ii][4]) / denom_c
                        thetas_out[ii] = th_c
                        if need_mult:
                            loss_c += alphas[ii] * th_c
                    if need_mult and loss_c > 0.0:
                        mult_comp_prod *= max(0.0, 1.0 - min(1.0, loss_c))
                    if need_cov and len(c_idxs) >= 2:
                        for a_pos in range(len(c_idxs)):
                            for b_pos in range(a_pos + 1, len(c_idxs)):
                                ia, ib = c_idxs[a_pos], c_idxs[b_pos]
                                joint_occ_override[(min(ia, ib), max(ia, ib))] = 0.0
            else:
                # 1D interval graph with steric clearance `steric_gap_nt` (and 35-nt cooperative reach when cooperative mode is active)
                comp_reach_nt = resolve_interaction_horizon_nt(steric_gap_nt, close_site_mode)
                by_start = sorted(tx_idxs, key=lambda ii: (activity_items[ii][1], activity_items[ii][2], ii))
                comps_tx: list[list[int]] = []
                cur_c = [by_start[0]]
                cur_end = activity_items[by_start[0]][2]
                for ii in by_start[1:]:
                    if activity_items[ii][1] <= cur_end + comp_reach_nt:
                        cur_c.append(ii)
                        if activity_items[ii][2] > cur_end:
                            cur_end = activity_items[ii][2]
                    else:
                        comps_tx.append(cur_c)
                        cur_c = [ii]
                        cur_end = activity_items[ii][2]
                comps_tx.append(cur_c)

                for comp_idxs in comps_tx:
                    if len(comp_idxs) == 1:
                        i0 = comp_idxs[0]
                        z0 = max(0.0, activity_items[i0][4])
                        th0 = z0 / (1.0 + z0)
                        thetas_out[i0] = th0
                        if need_mult and th0 > 0.0:
                            mult_comp_prod *= max(0.0, 1.0 - alphas[i0] * th0)
                        continue
                    s_end = sorted(comp_idxs, key=lambda ii: (activity_items[ii][2], activity_items[ii][1], ii))
                    m_c = len(s_end)
                    z_vec_c = [max(0.0, activity_items[ii][4]) for ii in s_end]
                    use_boltzmann_coop_z = close_site_mode in {
                        "proximate_cooperative",
                        "boltzmann_cooperative",
                        "boltzmann_cooperative_13nt",
                    }
                    if use_boltzmann_coop_z:
                        # Single-Hamiltonian detailed-balance Boltzmann cooperativity inside `ln Z` (`P1-01`)
                        spans_c = [(int(activity_items[ii][1]), int(activity_items[ii][2])) for ii in s_end]
                        ln_zc, th_vec_c, cov_c, adj_pairs_c = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                            spans_c,
                            z_vec_c,
                            steric_gap_nt=steric_gap_nt,
                            close_site_mode=close_site_mode,
                            compute_cov=False,
                        )
                        for loc_a in range(m_c):
                            ia = s_end[loc_a]
                            thetas_out[ia] = th_vec_c[loc_a]
                        # Record exact adjacent empty-interior pair probabilities `P_adj(loc_a -> loc_b)`
                        for (loc_a, loc_b), p_adj_ab in adj_pairs_c.items():
                            ia = s_end[loc_a]
                            ib = s_end[loc_b]
                            joint_occ_override[(min(ia, ib), max(ia, ib))] = p_adj_ab
                        if need_mult:
                            z_surv_c = [z_vec_c[loc_k] * max(0.0, 1.0 - alphas[s_end[loc_k]]) for loc_k in range(m_c)]
                            ln_z_surv, _, _ = eval_cooperative_transfer_matrix(
                                spans_c,
                                z_surv_c,
                                steric_gap_nt=steric_gap_nt,
                                close_site_mode=close_site_mode,
                                compute_cov=False,
                            )
                            mult_comp_prod *= max(0.0, min(1.0, math.exp(min(0.0, ln_z_surv - ln_zc))))
                    else:
                        pred_c: list[int] = []
                        _sp_c = (steric_gap_nt + 1) if steric_gap_nt > 0 else 0
                        for r_one in range(1, m_c + 1):
                            s_r = activity_items[s_end[r_one - 1]][1]
                            p_r = 0
                            for q_one in range(r_one - 1, 0, -1):
                                if activity_items[s_end[q_one - 1]][2] + _sp_c < s_r:
                                    p_r = q_one
                                    break
                            pred_c.append(p_r)
                        if need_cov:
                            ln_zc, th_vec_c, cov_c = _ec._eval_interval_dp_lnz_occupancies_and_cov(pred_c, z_vec_c)
                            for loc_a in range(m_c):
                                ia = s_end[loc_a]
                                thetas_out[ia] = th_vec_c[loc_a]
                                for loc_b in range(loc_a + 1, m_c):
                                    ib = s_end[loc_b]
                                    th_ab = max(0.0, th_vec_c[loc_a] * th_vec_c[loc_b] + cov_c[loc_a][loc_b])
                                    joint_occ_override[(min(ia, ib), max(ia, ib))] = th_ab
                        else:
                            ln_zc, th_vec_c = _ec._eval_interval_dp_lnz_and_occupancies(pred_c, z_vec_c)
                            for loc_a, ia in enumerate(s_end):
                                thetas_out[ia] = th_vec_c[loc_a]
                        if need_mult:
                            z_surv_c = [z_vec_c[loc_k] * max(0.0, 1.0 - alphas[s_end[loc_k]]) for loc_k in range(m_c)]
                            ln_z_surv = _ec._eval_interval_dp_lnz_only(pred_c, z_surv_c)
                            mult_comp_prod *= max(0.0, min(1.0, math.exp(min(0.0, ln_z_surv - ln_zc))))

    # Single-Hamiltonian empty-interior catalytic TNRC6-CCR4-NOT burst across all cooperative modes (`B-02`).
    coop_log_synergy = 0.0
    coop_kinetic_rate_synergy = 0.0
    if close_site_mode in COOPERATIVE_CLOSE_SITE_MODES and joint_occ_override:
        coop_fac = (
            COOP_CATALYTIC_BURST_PROXIMATE
            if close_site_mode == "proximate_cooperative"
            else COOP_CATALYTIC_BURST_BOLTZMANN
        )
        for (ia, ib), p_adj_ab in joint_occ_override.items():
            if p_adj_ab <= 0.0:
                continue
            eff_a = max(0.0, float(activity_items[ia][3]))
            eff_b = max(0.0, float(activity_items[ib][3]))
            coop_log_synergy += coop_fac * (eff_a + eff_b) * p_adj_ab
            rate_a = math.pow(2.0, min(4.5, eff_a)) - 1.0
            rate_b = math.pow(2.0, min(4.5, eff_b)) - 1.0
            coop_kinetic_rate_synergy += coop_fac * (rate_a + rate_b) * p_adj_ab

    if survival_formula == "multiplicative_destabilization":
        prod_tot = mult_comp_prod * (math.pow(2.0, -min(4.5, coop_log_synergy)) if coop_log_synergy > 0.0 else 1.0)
        return max(math.pow(2.0, -4.5), min(1.0, prod_tot)), thetas_out

    if survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}:
        rate_terms: list[float] = []
        for ii in range(n_it):
            th_ii = thetas_out[ii]
            if th_ii > 0.0:
                ev_ii = float(activity_items[ii][3])
                if ev_ii > 0.0:
                    rate_terms.append(((2.0 ** (4.5 if ev_ii > 4.5 else ev_ii)) - 1.0) * th_ii)
        rate_sum = math.fsum(rate_terms) + coop_kinetic_rate_synergy
        s_kin_v = 1.0 / (1.0 + (rate_sum if rate_sum > 0.0 else 0.0))
        if s_kin_v > 1.0:
            s_kin_v = 1.0
        elif s_kin_v < 0.04419417382415922:
            s_kin_v = 0.04419417382415922
        return s_kin_v, thetas_out

    l_raw = math.fsum(thetas_out[ii] * float(activity_items[ii][3]) for ii in range(n_it) if thetas_out[ii] > 0.0) + coop_log_synergy
    return math.pow(2.0, -min(4.5, max(0.0, l_raw))), thetas_out


def _solve_dense_linear_system_pivoted(mat: list[list[float]], rhs: list[float]) -> list[float] | None:
    """Solve dense square `mat @ x = rhs` via Gaussian elimination with partial pivoting; return None if singular."""
    m = len(rhs)
    if m == 0:
        return []
    aug = [list(mat[r]) + [rhs[r]] for r in range(m)]
    for col in range(m):
        piv = max(range(col, m), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) <= 1e-13:
            return None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = 1.0 / aug[col][col]
        row_c = aug[col]
        for r in range(col + 1, m):
            fac = aug[r][col] * inv_p
            if fac == 0.0:
                continue
            row_r = aug[r]
            for c_k in range(col, m + 1):
                row_r[c_k] -= fac * row_c[c_k]
    sol = [0.0] * m
    for r in range(m - 1, -1, -1):
        s_val = aug[r][m] - math.fsum(aug[r][c_k] * sol[c_k] for c_k in range(r + 1, m))
        if abs(aug[r][r]) <= 1e-13:
            return None
        sol[r] = s_val / aug[r][r]
    return sol


def _solve_lp_equalities_nonneg_simplex(
    eq_rows: list[list[float]],
    rhs_vec: list[float],
    cost_vec: list[float],
    *,
    maximize: bool = False,
) -> tuple[list[float] | None, float | None, bool]:
    """Solve `min/max cost^T y` subject to `eq_rows @ y == rhs_vec, y >= 0` with Two-Phase Bland's-rule Simplex + dual optimality certificate."""
    m_rows = len(eq_rows)
    n_vars = len(cost_vec)
    if m_rows == 0 or n_vars == 0:
        return None, None, False

    c_min = [-float(v) if maximize else float(v) for v in cost_vec]
    orig_a: list[list[float]] = []
    orig_b: list[float] = []
    for i in range(m_rows):
        bi = float(rhs_vec[i])
        if bi < 0.0:
            orig_a.append([-float(v) for v in eq_rows[i]])
            orig_b.append(-bi)
        else:
            orig_a.append([float(v) for v in eq_rows[i]])
            orig_b.append(bi)

    # Phase I tableau: [structural 0..n_vars-1 | artificial n_vars..n_vars+m_rows-1 | rhs]
    n_tot = n_vars + m_rows
    rhs_col = n_tot
    tab: list[list[float]] = []
    # Small deterministic lexicographic perturbation prevents degenerate stalling while preserving optimal basis
    for i in range(m_rows):
        row_t = list(orig_a[i]) + [1.0 if a_k == i else 0.0 for a_k in range(m_rows)] + [orig_b[i] + 1e-13 * (i + 1)]
        tab.append(row_t)
    basis = [n_vars + i for i in range(m_rows)]

    if n_tot >= 24 and _ec.HAS_NUMPY:
        tab_np = _ec.np.asarray(tab, dtype=_ec.np.float64)

        def _pivot_np(piv_r: int, enter_c: int, active_cols: int) -> None:
            pv = float(tab_np[piv_r, enter_c])
            inv_pv = 1.0 / pv
            tab_np[piv_r, :active_cols] *= inv_pv
            tab_np[piv_r, rhs_col] *= inv_pv
            tab_np[piv_r, enter_c] = 1.0
            col_vec = tab_np[:, enter_c].copy()
            col_vec[piv_r] = 0.0
            nz_mask = _ec.np.abs(col_vec) > 1e-16
            if _ec.np.any(nz_mask):
                tab_np[nz_mask, :active_cols] -= col_vec[nz_mask, None] * tab_np[piv_r, :active_cols]
                tab_np[nz_mask, rhs_col] -= col_vec[nz_mask] * tab_np[piv_r, rhs_col]
            tab_np[:, enter_c] = 0.0
            tab_np[piv_r, enter_c] = 1.0
            basis[piv_r] = enter_c

        def _run_phase_np(obj_costs: list[float], active_cols: int, max_pivots: int) -> bool:
            obj_arr = _ec.np.asarray(obj_costs, dtype=_ec.np.float64)
            dantzig_cutoff = max(24, 4 * m_rows)
            for _it in range(max_pivots):
                cb_arr = obj_arr[basis]
                rc_arr = obj_arr[:active_cols] - cb_arr @ tab_np[:, :active_cols]
                if _it < dantzig_cutoff:
                    j_min = int(_ec.np.argmin(rc_arr))
                    enter_col = j_min if float(rc_arr[j_min]) < -1e-11 else -1
                else:
                    neg_idx = _ec.np.flatnonzero(rc_arr < -1e-11)
                    enter_col = int(neg_idx[0]) if neg_idx.size > 0 else -1
                if enter_col < 0:
                    return True
                col_a = tab_np[:, enter_col]
                leave_row = -1
                best_ratio = math.inf
                best_bvar = n_tot + 1
                for r_i in range(m_rows):
                    aij = float(col_a[r_i])
                    if aij > 1e-11:
                        rat = max(0.0, float(tab_np[r_i, rhs_col])) / aij
                        if rat < best_ratio - 1e-14 or (abs(rat - best_ratio) <= 1e-14 and basis[r_i] < best_bvar):
                            best_ratio = rat
                            leave_row = r_i
                            best_bvar = basis[r_i]
                if leave_row < 0:
                    return False
                _pivot_np(leave_row, enter_col, active_cols)
            return False

        p1_costs = [0.0] * n_vars + [1.0] * m_rows
        if not _run_phase_np(p1_costs, n_tot, max_pivots=max(400, 8 * n_tot)):
            return None, None, False
        active_row_mask = [True] * m_rows
        for r_i in range(m_rows):
            if basis[r_i] >= n_vars:
                nz_j = _ec.np.flatnonzero(_ec.np.abs(tab_np[r_i, :n_vars]) > 1e-9)
                if nz_j.size > 0:
                    _pivot_np(r_i, int(nz_j[0]), n_tot)
                else:
                    if abs(orig_b[r_i]) > 1e-8:
                        return None, None, False
                    active_row_mask[r_i] = False
        if not all(active_row_mask):
            kept_rows = [r_i for r_i in range(m_rows) if active_row_mask[r_i]]
            orig_a = [orig_a[r_i] for r_i in kept_rows]
            orig_b = [orig_b[r_i] for r_i in kept_rows]
            tab_np = tab_np[kept_rows, :]
            basis = [basis[r_i] for r_i in kept_rows]
            m_rows = len(kept_rows)
            if m_rows == 0:
                return None, None, False
        if any(b_idx >= n_vars for b_idx in basis):
            return None, None, False
        b_mat_p1 = [[orig_a[r_i][basis[c_i]] for c_i in range(m_rows)] for r_i in range(m_rows)]
        yb_p1 = _solve_dense_linear_system_pivoted(b_mat_p1, orig_b)
        if yb_p1 is not None and min(yb_p1) >= -1e-9:
            for r_i in range(m_rows):
                tab_np[r_i, rhs_col] = max(0.0, yb_p1[r_i]) + 1e-14 * (r_i + 1)
        p2_costs = list(c_min) + [0.0] * len(eq_rows)
        if not _run_phase_np(p2_costs, n_vars, max_pivots=max(600, 12 * n_vars)):
            return None, None, False
    else:
        def _pivot(piv_r: int, enter_c: int, active_cols: int) -> None:
            inv_pv = 1.0 / tab[piv_r][enter_c]
            prow = tab[piv_r]
            for c_i in range(active_cols):
                prow[c_i] *= inv_pv
            prow[rhs_col] *= inv_pv
            prow[enter_c] = 1.0
            for r_i in range(m_rows):
                if r_i == piv_r:
                    continue
                rrow = tab[r_i]
                fac = rrow[enter_c]
                if abs(fac) <= 1e-16:
                    rrow[enter_c] = 0.0
                    continue
                for c_i in range(active_cols):
                    rrow[c_i] -= fac * prow[c_i]
                rrow[rhs_col] -= fac * prow[rhs_col]
                rrow[enter_c] = 0.0
            basis[piv_r] = enter_c

        def _run_phase(obj_costs: list[float], active_cols: int, max_pivots: int) -> bool:
            dantzig_cutoff = max(24, 4 * m_rows)
            for _it in range(max_pivots):
                cb = [obj_costs[b_idx] for b_idx in basis]
                enter_col = -1
                if _it < dantzig_cutoff:
                    best_rc = -1e-11
                    for j in range(active_cols):
                        rc_j = obj_costs[j] - math.fsum(cb[r_i] * tab[r_i][j] for r_i in range(m_rows))
                        if rc_j < best_rc:
                            best_rc = rc_j
                            enter_col = j
                else:
                    for j in range(active_cols):
                        rc_j = obj_costs[j] - math.fsum(cb[r_i] * tab[r_i][j] for r_i in range(m_rows))
                        if rc_j < -1e-11:
                            enter_col = j
                            break  # Bland's anti-cycling fallback after Dantzig phase
                if enter_col < 0:
                    return True
                leave_row = -1
                best_ratio = math.inf
                best_bvar = n_tot + 1
                for r_i in range(m_rows):
                    aij = tab[r_i][enter_col]
                    if aij > 1e-11:
                        rat = max(0.0, tab[r_i][rhs_col]) / aij
                        if rat < best_ratio - 1e-14 or (abs(rat - best_ratio) <= 1e-14 and basis[r_i] < best_bvar):
                            best_ratio = rat
                            leave_row = r_i
                            best_bvar = basis[r_i]
                if leave_row < 0:
                    return False
                _pivot(leave_row, enter_col, active_cols)
            return False

        p1_costs = [0.0] * n_vars + [1.0] * m_rows
        if not _run_phase(p1_costs, n_tot, max_pivots=max(400, 8 * n_tot)):
            return None, None, False

        # Drive any degenerate artificial variables out of the basis before Phase II
        active_row_mask = [True] * m_rows
        for r_i in range(m_rows):
            if basis[r_i] >= n_vars:
                swapped = False
                for j in range(n_vars):
                    if abs(tab[r_i][j]) > 1e-9:
                        _pivot(r_i, j, n_tot)
                        swapped = True
                        break
                if not swapped:
                    if abs(orig_b[r_i]) > 1e-8:
                        return None, None, False
                    active_row_mask[r_i] = False

        if not all(active_row_mask):
            kept_rows = [r_i for r_i in range(m_rows) if active_row_mask[r_i]]
            orig_a = [orig_a[r_i] for r_i in kept_rows]
            orig_b = [orig_b[r_i] for r_i in kept_rows]
            tab = [tab[r_i] for r_i in kept_rows]
            basis = [basis[r_i] for r_i in kept_rows]
            m_rows = len(kept_rows)
            if m_rows == 0:
                return None, None, False

        if any(b_idx >= n_vars for b_idx in basis):
            return None, None, False

        # Restore exact unperturbed RHS in current basis `A_B^{-1} orig_b` before Phase II
        b_mat_p1 = [[orig_a[r_i][basis[c_i]] for c_i in range(m_rows)] for r_i in range(m_rows)]
        yb_p1 = _solve_dense_linear_system_pivoted(b_mat_p1, orig_b)
        if yb_p1 is not None and min(yb_p1) >= -1e-9:
            for r_i in range(m_rows):
                tab[r_i][rhs_col] = max(0.0, yb_p1[r_i]) + 1e-14 * (r_i + 1)

        p2_costs = list(c_min) + [0.0] * len(eq_rows)
        if not _run_phase(p2_costs, n_vars, max_pivots=max(600, 12 * n_vars)):
            return None, None, False

    # Re-solve primal `A_B y_B = b` and dual `A_B^T pi = c_B` from original unpivoted equations for exactness + certificate
    b_mat = [[orig_a[r_i][basis[c_i]] for c_i in range(m_rows)] for r_i in range(m_rows)]
    yb_exact = _solve_dense_linear_system_pivoted(b_mat, orig_b)
    bt_mat = [[orig_a[c_i][basis[r_i]] for c_i in range(m_rows)] for r_i in range(m_rows)]
    cb_exact = [c_min[basis[r_i]] for r_i in range(m_rows)]
    pi_exact = _solve_dense_linear_system_pivoted(bt_mat, cb_exact)
    if yb_exact is None or pi_exact is None:
        return None, None, False
    if min(yb_exact) < -1e-7:
        return None, None, False

    y_sol = [0.0] * n_vars
    for r_i, b_col in enumerate(basis):
        y_sol[b_col] = max(0.0, yb_exact[r_i])

    max_eq_err = max(
        abs(math.fsum(orig_a[r_i][j] * y_sol[j] for j in range(n_vars)) - orig_b[r_i])
        for r_i in range(m_rows)
    )
    min_rc = min(
        c_min[j] - math.fsum(pi_exact[r_i] * orig_a[r_i][j] for r_i in range(m_rows))
        for j in range(n_vars)
    )
    primal_obj_min = math.fsum(c_min[j] * y_sol[j] for j in range(n_vars))
    dual_obj_min = math.fsum(pi_exact[r_i] * orig_b[r_i] for r_i in range(m_rows))
    certified = (max_eq_err <= 1e-7) and (min_rc >= -1e-7) and (abs(primal_obj_min - dual_obj_min) <= 1e-7)
    final_obj = -primal_obj_min if maximize else primal_obj_min
    return y_sol, final_obj, certified


def _build_dispersed_gene_subpopulations(
    phys_keys: list[tuple[str, int, int]],
    u_g_list: list[float],
    load_list: list[float],
) -> tuple[list[tuple[float, list[int]]], float]:
    """Construct maximally dispersed (counter-monotonic water-filling) transcript subpopulations across all physical sites of a gene.

    Returns `(subpop_specs, max_pairwise_frechet_width_across_physical_sites)`.
    """
    by_phys: dict[tuple[str, int, int], list[int]] = {}
    phys_u: dict[tuple[str, int, int], float] = {}
    phys_load: dict[tuple[str, int, int], float] = {}
    for j_idx, pk in enumerate(phys_keys):
        by_phys.setdefault(pk, []).append(j_idx)
        uv = max(0.0, min(1.0, float(u_g_list[j_idx])))
        if pk not in phys_u or uv > phys_u[pk]:
            phys_u[pk] = uv
        phys_load[pk] = phys_load.get(pk, 0.0) + max(0.0, float(load_list[j_idx]))

    uniq_pks = sorted(by_phys.keys(), key=lambda pk: (-phys_load[pk], pk[0], pk[1], pk[2]))
    max_fw = 0.0
    for i_p in range(len(uniq_pks)):
        ui = phys_u[uniq_pks[i_p]]
        for j_p in range(i_p + 1, len(uniq_pks)):
            uj = phys_u[uniq_pks[j_p]]
            fw_ij = max(0.0, min(ui, uj) - max(0.0, ui + uj - 1.0))
            if fw_ij > max_fw:
                max_fw = fw_ij

    if len(uniq_pks) <= 1:
        if not uniq_pks:
            return [], 0.0
        u0 = phys_u[uniq_pks[0]]
        return ([(u0, list(range(len(phys_keys))))] if u0 > 1e-12 else []), 0.0

    # Buckets `(weight, tuple_of_phys_indices, cumulative_load)` partitioning [0, 1]
    buckets: list[tuple[float, tuple[int, ...], float]] = [(1.0, (), 0.0)]
    for p_idx, pk in enumerate(uniq_pks):
        u_p = phys_u[pk]
        l_p = max(1e-9, phys_load[pk])
        if u_p <= 1e-12:
            continue
        if u_p >= 1.0 - 1e-11:
            buckets = [(w_b, pset + (p_idx,), ld_b + l_p) for w_b, pset, ld_b in buckets]
            continue
        ordered_b = sorted(buckets, key=lambda b: (b[2], len(b[1]), b[1]))
        rem = u_p
        next_buckets: list[tuple[float, tuple[int, ...], float]] = []
        for w_b, pset, ld_b in ordered_b:
            if rem <= 1e-13:
                next_buckets.append((w_b, pset, ld_b))
            elif w_b <= rem + 1e-13:
                next_buckets.append((w_b, pset + (p_idx,), ld_b + l_p))
                rem = max(0.0, rem - w_b)
            else:
                next_buckets.append((rem, pset + (p_idx,), ld_b + l_p))
                next_buckets.append((w_b - rem, pset, ld_b))
                rem = 0.0
        merged_b: dict[tuple[int, ...], tuple[float, float]] = {}
        for w_b, pset, ld_b in next_buckets:
            if w_b <= 1e-13:
                continue
            if pset in merged_b:
                merged_b[pset] = (merged_b[pset][0] + w_b, ld_b)
            else:
                merged_b[pset] = (w_b, ld_b)
        buckets = [(wv, ps, ldv) for ps, (wv, ldv) in merged_b.items()]

    out_specs: list[tuple[float, list[int]]] = []
    for w_b, pset, _ld in buckets:
        if not pset or w_b <= 1e-12:
            continue
        j_merged: list[int] = []
        for p_idx in pset:
            j_merged.extend(by_phys[uniq_pks[p_idx]])
        j_merged.sort()
        out_specs.append((w_b, j_merged))
    return out_specs, max_fw


def _build_subpop_pred_idx(
    entries: list[tuple[int, int, int, int]],
    sub_indices: list[int],
    overlap_mode: str,
    steric_gap_nt: int = 0,
) -> list[int]:
    """Build 1-based non-overlapping predecessor index list for an isoform's active subset of sorted intervals."""
    m_sub = len(sub_indices)
    if overlap_mode == "exact_coordinate_only" or m_sub <= 1:
        return [0] * m_sub
    pred_sub: list[int] = []
    _sp_sub = (steric_gap_nt + 1) if steric_gap_nt > 0 else 0
    for k_one in range(1, m_sub + 1):
        s_k = entries[sub_indices[k_one - 1]][0]
        p_k = 0
        for q_one in range(k_one - 1, 0, -1):
            if entries[sub_indices[q_one - 1]][1] + _sp_sub < s_k:
                p_k = q_one
                break
        pred_sub.append(p_k)
    return pred_sub


def _index_serialized_cf_entries(
    raw_entries: list[list[Any]],
) -> dict[tuple[str, str, int, int, int], tuple[str, int, int, float, float, float, int, bool]]:
    """Index serialized counterfactual site records `[m_n, tx_m, us_c, ue_c, u_v, re_v, val_v, is_act_flag, opt_ugid]`."""
    dup_cnt: Counter[tuple[str, str, int, int]] = Counter()
    indexed: dict[tuple[str, str, int, int, int], tuple[str, int, int, float, float, float, int, bool]] = {}
    for ent in raw_entries:
        m_n = str(ent[0])
        tx_m = str(ent[1] or "")
        tx_b = tx_m.split(".", 1)[0] if tx_m else ""
        us_c = int(ent[2])
        ue_c = int(ent[3])
        u_v = float(ent[4])
        re_v = float(ent[5])
        val_v = float(ent[6])
        flag_v = int(ent[7]) if len(ent) >= 8 else 0
        ugid_v = int(ent[8]) if len(ent) >= 9 else -1
        base_k = (m_n, tx_b, us_c, ue_c)
        slot_i = dup_cnt[base_k]
        dup_cnt[base_k] += 1
        indexed[(m_n, tx_b, us_c, ue_c, slot_i)] = (tx_m, us_c, ue_c, u_v, re_v, val_v, ugid_v, flag_v >= 1)
    return indexed


def evaluate_tandem_apa_threshold_sweep_bounds(
    sites_a: list[list[Any]] | None,
    sites_b: list[list[Any]] | None,
    *,
    mid_lfc: float,
    tf_lfc_offset: float = 0.0,
    survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    overlap_mode: str = "competitive",
    steric_gap_nt: int = 0,
    close_site_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
) -> tuple[float, float]:
    """Exact Tandem-APA Threshold Sweep (`P1-02`) over nested polyadenylation cleavage states `tau in {1.0} U {u_r} U {0+}`.

    - At `tau = 1.0 - 1e-9` (maximally shortened proliferative 3'UTR), retains ALL constitutive proximal sites (`u_r >= 1`),
      NEVER wiping out proximal repression (`0.0` bug eliminated!).
    - At `tau = 0+` (full-length longest 3'UTR), retains all sites (`u_r > 0`) at 100% availability via the exact survival
      Hamiltonian `log2(S_B(retained) / S_A(retained))`, NEVER dividing proximal repression by a minor distal `u_r = 0.06`!
    - Unperturbed background miRNAs have identical activities in `A` and `B`, cancelling out exactly (`S_B == S_A`) at every `tau`.
    """
    list_a = sites_a or []
    list_b = sites_b or []
    if not list_a and not list_b:
        return mid_lfc, mid_lfc
    map_a = _index_serialized_cf_entries(list_a)
    map_b = _index_serialized_cf_entries(list_b)
    union_keys = sorted(set(map_a.keys()) | set(map_b.keys()))
    if not union_keys:
        return mid_lfc, mid_lfc

    phys_to_uk_idxs: dict[tuple[str, int, int], list[int]] = {}
    phys_u: dict[tuple[str, int, int], float] = {}
    for k_i, uk in enumerate(union_keys):
        src = map_b.get(uk) or map_a[uk]
        tx_m, us_c, ue_c, u_v, _re_v, _val_v, ugid_v, _is_act = src
        tx_b = tx_m.split(".", 1)[0] if tx_m else ""
        if ue_c > 0:
            pk = (tx_b, us_c, ue_c)
        elif ugid_v >= 0:
            pk = (tx_b, -(ugid_v + 1), 0)
        else:
            pk = (tx_b, -(k_i + 1), 0)
        phys_to_uk_idxs.setdefault(pk, []).append(k_i)
        uv_clamped = max(0.0, min(1.0, float(u_v)))
        if pk not in phys_u or uv_clamped > phys_u[pk]:
            phys_u[pk] = uv_clamped

    has_any_distal = any(1e-6 < uv < 1.0 - 1e-6 for uv in phys_u.values())
    if not has_any_distal:
        return mid_lfc, mid_lfc

    # Group sites by transcript (`tx_b`) so mutually exclusive ALE transcripts are evaluated separately (convex hull)
    # rather than summed onto one molecule, and order sites along each transcript strictly 5' -> 3' by `(ue_c, us_c)` (`B-04`)!
    pks_by_tx: dict[str, list[tuple[str, int, int]]] = {}
    for pk in phys_to_uk_idxs:
        pks_by_tx.setdefault(pk[0], []).append(pk)

    eval_lfcs: list[float] = [float(mid_lfc)]
    seen_subsets: set[tuple[tuple[str, int, int], ...]] = set()
    for _tx_k, tx_pks in sorted(pks_by_tx.items()):
        # Known coordinates (`ue > 0`) sorted strictly 5' -> 3' by `(ue, us)`; coordinate-less entries stay constitutive
        coord_pks = sorted([pk for pk in tx_pks if pk[2] > 0 and phys_u[pk] > 1e-9], key=lambda pk: (pk[2], pk[1]))
        unk_pks = sorted([pk for pk in tx_pks if pk[2] <= 0 and phys_u[pk] > 1e-9])
        if not coord_pks and not unk_pks:
            continue
        # Candidate 3' cleavage cutoffs: just upstream of every distal site (`u < 1`), plus full-length 3' end
        prefix_lengths: list[int] = []
        for idx_p, pk_c in enumerate(coord_pks):
            if phys_u[pk_c] < 1.0 - 1e-6:
                prefix_lengths.append(idx_p)  # Cleavage upstream of `pk_c` retains `coord_pks[:idx_p]`
        prefix_lengths.append(len(coord_pks))
        for p_len in prefix_lengths:
            retained = tuple([*unk_pks, *coord_pks[:p_len]])
            if retained in seen_subsets:
                continue
            seen_subsets.add(retained)
            if not retained:
                # Only allow complete 3'UTR site loss if the most-5' site itself had `phys_u < 1.0`
                eval_lfcs.append(float(tf_lfc_offset))
                continue
            uk_sub: list[int] = []
            for pk in retained:
                uk_sub.extend(phys_to_uk_idxs[pk])
            uk_sub.sort()
            items_a: list[tuple[str, int, int, float, float, int, bool]] = []
            items_b: list[tuple[str, int, int, float, float, int, bool]] = []
            for k_i in uk_sub:
                uk = union_keys[k_i]
                ra = map_a.get(uk)
                if ra is not None and ra[5] > 0.0:
                    items_a.append((ra[0], ra[1], ra[2], ra[4], ra[5], ra[6], ra[7]))
                rb = map_b.get(uk)
                if rb is not None and rb[5] > 0.0:
                    items_b.append((rb[0], rb[1], rb[2], rb[4], rb[5], rb[6], rb[7]))
            sa_v, _ = _eval_subpop_survival_and_thetas_from_activities(
                items_a,
                overlap_mode=overlap_mode,
                steric_gap_nt=steric_gap_nt,
                survival_formula=survival_formula,
                close_site_mode=close_site_mode,
            )
            sb_v, _ = _eval_subpop_survival_and_thetas_from_activities(
                items_b,
                overlap_mode=overlap_mode,
                steric_gap_nt=steric_gap_nt,
                survival_formula=survival_formula,
                close_site_mode=close_site_mode,
            )
            lfc_tau = float(tf_lfc_offset) + math.log2(max(1e-12, sb_v) / max(1e-12, sa_v))
            eval_lfcs.append(lfc_tau)

    return min(eval_lfcs), max(eval_lfcs)


def _refine_isoform_bounds_via_woodbury_snap(
    g_sym: str,
    res_iso: dict[str, Any],
    snap_a: dict[str, Any] | None,
    snap_b: dict[str, Any] | None,
    mid_lfc: float,
) -> tuple[float, float]:
    """Bidirectional multi-site rank-1 Schur/Woodbury coupled-equilibrium isoform bound refinement (`B-04`)."""
    lo_fixed = float(res_iso["minLog2FC"])
    hi_fixed = float(res_iso["maxLog2FC"])
    fw_max = max(0.0, float(res_iso.get("maxPairwiseFrechetWidth") or 0.0))
    if fw_max <= 1e-9 or (snap_a is None and snap_b is None):
        return min(mid_lfc, lo_fixed), max(mid_lfc, hi_fixed)

    def _max_state_lfc_pad(snap_cur: dict[str, Any] | None) -> float:
        if snap_cur is None:
            return 0.0
        g2i_c: dict[str, int] = snap_cur.get("g2i") or {}
        gi_c = g2i_c.get(g_sym, -1)
        m_list_c: list[float] = snap_cur.get("m_conc_list") or []
        if gi_c < 0 or gi_c >= len(m_list_c):
            return 0.0
        m_gc = float(m_list_c[gi_c])
        if m_gc <= 0.0:
            return 0.0
        w_idx: dict[int, list[tuple[dict[str, Any], list[int], float]]] | None = snap_cur.get("_woodbury_gene_index")
        if w_idx is None:
            w_idx = {}
            recs_c: list[dict[str, Any]] = snap_cur.get("active_group_records") or []
            for rec in recs_c:
                f0 = float(rec.get("f_free") or 0.0)
                if f0 <= 0.0:
                    continue
                s_gi = rec.get("s_gi") or []
                if not s_gi:
                    continue
                if _ec.HAS_NUMPY and "ka_arr" in rec and "mol_site" in rec:
                    ka_np = rec["ka_arr"]
                    mol_np = rec["mol_site"]
                    pos_m = ka_np > 0.0
                    if _ec.np.any(pos_m):
                        dn_np = 1.0 + ka_np[pos_m] * f0
                        j_diag = 1.0 + float(_ec.np.sum(mol_np[pos_m] * ka_np[pos_m] / (dn_np * dn_np)))
                    else:
                        j_diag = 1.0
                else:
                    s_ka = rec.get("s_ka") or []
                    s_mol = rec.get("s_mol") or []
                    j_diag = 1.0 + math.fsum(
                        float(s_mol[idx]) * float(s_ka[idx]) / ((1.0 + float(s_ka[idx]) * f0) ** 2)
                        for idx in range(min(len(s_ka), len(s_mol)))
                        if float(s_ka[idx]) > 0.0
                    )
                by_gi_loc: dict[int, list[int]] = {}
                for idx_s, gi_s in enumerate(s_gi):
                    if gi_s >= 0:
                        by_gi_loc.setdefault(gi_s, []).append(idx_s)
                for gi_k, idxs_k in by_gi_loc.items():
                    w_idx.setdefault(gi_k, []).append((rec, idxs_k, j_diag))
            snap_cur["_woodbury_gene_index"] = w_idx

        cand_entries = w_idx.get(gi_c)
        if not cand_entries:
            return 0.0
        best_pad = 0.0
        for rec, g_idxs, j_diag in cand_entries:
            f0 = float(rec.get("f_free") or 0.0)
            if f0 <= 0.0:
                continue
            s_ka = rec.get("s_ka") or []
            s_mol = rec.get("s_mol") or []
            s_raw_eff = rec.get("s_raw_eff") or []
            mol_g_tot = math.fsum(float(s_mol[idx]) for idx in g_idxs)
            if mol_g_tot <= 0.0:
                continue
            ka_rep = math.fsum(float(s_mol[idx]) * float(s_ka[idx]) for idx in g_idxs) / mol_g_tot
            sens_g = math.fsum(
                max(0.25, float(s_raw_eff[idx]) if idx < len(s_raw_eff) else 0.5)
                * (float(s_ka[idx]) * f0 / ((1.0 + float(s_ka[idx]) * f0) ** 2))
                for idx in g_idxs
            )
            eff_mult = max(0.5, min(3.2, 1.442695 * max(0.35, sens_g * len(g_idxs))))
            delta_m = min(mol_g_tot, fw_max * m_gc * len(g_idxs))
            f_hi = woodbury_rank1_free_guide_shift(
                f0, j_diag, ka_old=ka_rep, ka_new=ka_rep, mol_old=mol_g_tot, mol_new=max(0.0, mol_g_tot - delta_m)
            )
            rel_shift = abs(f_hi - f0) / max(1e-30, f0)
            cand_pad = eff_mult * rel_shift
            if cand_pad > best_pad:
                best_pad = cand_pad
        return best_pad

    pad = min(1.50, _max_state_lfc_pad(snap_a) + _max_state_lfc_pad(snap_b))
    return min(mid_lfc, lo_fixed - pad), max(mid_lfc, hi_fixed + pad)


def evaluate_shared_isoform_lfc_bounds(
    sites_a: list[list[Any]] | None,
    sites_b: list[list[Any]] | None,
    *,
    mid_lfc: float,
    tf_lfc_offset: float = 0.0,
    survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    coupled_kinetic_calibration_mode: str = DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    overlap_mode: str = "competitive",
    steric_gap_nt: int = 0,
    close_site_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    max_exact_ambiguous_sites: int = MAX_EXACT_ISOFORM_LFP_AMBIGUOUS_SITES,
) -> dict[str, Any]:
    """Optimize `log2(S_B(p) / S_A(p))` over a SINGLE shared transcript subpopulation mixture `p` satisfying site marginals `u_j`.

    - When the number of partial-retention physical sites `K_amb in {0, 1}`, the joint distribution is uniquely fixed by `u_j`
      (`guarantee = 'exact_unique_configuration'`).
    - When `2 <= K_amb <= max_exact_ambiguous_sites` (`8`), solves the Charnes-Cooper Linear-Fractional Program to certified
      global optimality (`guarantee = 'exact_charnes_cooper_lfp'`), returning the exact min/max `log2FC` and extremal transcript
      mixtures `minIsoformProfiles` / `maxIsoformProfiles` (so coupled target-depletion equilibrium can also be re-solved when
      overlapping sites are present).
    - When `K_amb > max_exact_ambiguous_sites` (or LP dual certification is unavailable), evaluates shared valid mixtures
      (`nested_shared`, `dispersed_a_shared`, `dispersed_b_shared`, `dispersed_diff_shared`) with identical `p` in numerator &
      denominator and marks `guarantee = 'sampled_shared_configurations_range_only'` so `robust` is never falsely asserted!
    """
    list_a = sites_a or []
    list_b = sites_b or []
    if not list_a and not list_b:
        return {
            "minLog2FC": mid_lfc,
            "maxLog2FC": mid_lfc,
            "nestedSharedLog2FC": mid_lfc,
            "dispersedSharedLog2FC": mid_lfc,
            "ambiguousPhysicalSiteCount": 0,
            "totalPhysicalSiteCount": 0,
            "hasOverlappingAmbiguousSites": False,
            "maxPairwiseFrechetWidth": 0.0,
            "boundGuarantee": "exact_unique_configuration",
            "certifiedGlobalBounds": True,
            "minIsoformProfiles": None,
            "maxIsoformProfiles": None,
        }

    map_a = _index_serialized_cf_entries(list_a)
    map_b = _index_serialized_cf_entries(list_b)
    union_keys = sorted(set(map_a.keys()) | set(map_b.keys()))
    if not union_keys:
        return {
            "minLog2FC": mid_lfc,
            "maxLog2FC": mid_lfc,
            "nestedSharedLog2FC": mid_lfc,
            "dispersedSharedLog2FC": mid_lfc,
            "ambiguousPhysicalSiteCount": 0,
            "totalPhysicalSiteCount": 0,
            "hasOverlappingAmbiguousSites": False,
            "maxPairwiseFrechetWidth": 0.0,
            "boundGuarantee": "exact_unique_configuration",
            "certifiedGlobalBounds": True,
            "minIsoformProfiles": None,
            "maxIsoformProfiles": None,
        }

    # Group union entries by physical binding site `(tx_base, us_c, ue_c)` (or distinct unpositioned slot)
    phys_to_uk_idxs: dict[tuple[str, int, int], list[int]] = {}
    phys_u: dict[tuple[str, int, int], float] = {}
    phys_coords: dict[tuple[str, int, int], tuple[str, int, int]] = {}
    for k_i, uk in enumerate(union_keys):
        src = map_b.get(uk) or map_a[uk]
        tx_m, us_c, ue_c, u_v, _re_v, _val_v, ugid_v, _is_act = src
        tx_b = tx_m.split(".", 1)[0] if tx_m else ""
        if ue_c > 0:
            pk = (tx_b, us_c, ue_c)
        elif ugid_v >= 0:
            pk = (tx_b, -(ugid_v + 1), 0)
        else:
            pk = (tx_b, -(k_i + 1), 0)
        phys_to_uk_idxs.setdefault(pk, []).append(k_i)
        uv_clamped = max(0.0, min(1.0, u_v))
        if pk not in phys_u or uv_clamped > phys_u[pk]:
            phys_u[pk] = uv_clamped
        phys_coords[pk] = (tx_m, us_c, ue_c)

    ordered_pks = sorted(phys_to_uk_idxs.keys())
    always_pks = [pk for pk in ordered_pks if phys_u[pk] >= 1.0 - 1e-9]
    ambig_pks = [pk for pk in ordered_pks if 1e-9 < phys_u[pk] < 1.0 - 1e-9]
    k_amb = len(ambig_pks)

    max_fw = 0.0
    for i_p in range(len(ordered_pks)):
        ui = phys_u[ordered_pks[i_p]]
        for j_p in range(i_p + 1, len(ordered_pks)):
            uj = phys_u[ordered_pks[j_p]]
            fw = max(0.0, min(ui, uj) - max(0.0, ui + uj - 1.0))
            if fw > max_fw:
                max_fw = fw

    # Check whether any ambiguous physical site sterically overlaps another active physical site on the gene
    has_overlapping_ambig = False
    if overlap_mode != "independent" and k_amb >= 1:
        for pk_a in ambig_pks:
            txb_a, us_a, ue_a = pk_a
            if ue_a <= 0:
                continue
            for pk_b in ordered_pks:
                if pk_a == pk_b:
                    continue
                txb_b, us_b, ue_b = pk_b
                if ue_b <= 0:
                    continue
                if txb_a and txb_b and txb_a != txb_b:
                    continue
                eff_iso_horizon_nt = resolve_interaction_horizon_nt(steric_gap_nt, close_site_mode)
                ov_ab = (
                    (us_a == us_b and ue_a == ue_b)
                    if overlap_mode == "exact_coordinate_only"
                    else (max(us_a, us_b) <= min(ue_a, ue_b) + eff_iso_horizon_nt)
                )
                if ov_ab:
                    has_overlapping_ambig = True
                    break
            if has_overlapping_ambig:
                break

    def _eval_subset_surv_pair_uncached(retained_pks: tuple[tuple[str, int, int], ...]) -> tuple[float, float]:
        if not retained_pks:
            return 1.0, 1.0
        uk_sub: list[int] = []
        for pk in retained_pks:
            uk_sub.extend(phys_to_uk_idxs[pk])
        uk_sub.sort()
        items_a: list[tuple[str, int, int, float, float, int, bool]] = []
        items_b: list[tuple[str, int, int, float, float, int, bool]] = []
        for k_i in uk_sub:
            uk = union_keys[k_i]
            ra = map_a.get(uk)
            if ra is not None and ra[5] > 0.0:
                items_a.append((ra[0], ra[1], ra[2], ra[4], ra[5], ra[6], ra[7]))
            rb = map_b.get(uk)
            if rb is not None and rb[5] > 0.0:
                items_b.append((rb[0], rb[1], rb[2], rb[4], rb[5], rb[6], rb[7]))
        sa_v, _ = _eval_subpop_survival_and_thetas_from_activities(
            items_a,
            overlap_mode=overlap_mode,
            steric_gap_nt=steric_gap_nt,
            survival_formula=survival_formula,
            close_site_mode=close_site_mode,
        )
        sb_v, _ = _eval_subpop_survival_and_thetas_from_activities(
            items_b,
            overlap_mode=overlap_mode,
            steric_gap_nt=steric_gap_nt,
            survival_formula=survival_formula,
            close_site_mode=close_site_mode,
        )
        return sa_v, sb_v

    subset_surv_memo: dict[tuple[tuple[str, int, int], ...], tuple[float, float]] = {(): (1.0, 1.0)}
    # Decompose `ordered_pks` into connected interaction components ONLY when `close_site_mode` is non-cooperative
    # (`B-02`: cooperative modes interact out to `35 nt` and have non-additive catalytic pair synergy)
    use_comp_additive_decomp = (
        close_site_mode not in COOPERATIVE_CLOSE_SITE_MODES
        and survival_formula == "additive_log_efficacy"
        and len(ordered_pks) >= 2
    )
    pk_ov_comps: list[list[tuple[str, int, int]]] = []
    comp_load_memo: list[dict[tuple[tuple[str, int, int], ...], tuple[float, float] | None]] = []
    min_cap_floor_comp = math.pow(2.0, -4.499)
    if use_comp_additive_decomp:
        n_pk_tot = len(ordered_pks)
        visited_pk = [False] * n_pk_tot
        for i_pk in range(n_pk_tot):
            if visited_pk[i_pk]:
                continue
            comp_q = [i_pk]
            visited_pk[i_pk] = True
            q_head = 0
            while q_head < len(comp_q):
                u_idx = comp_q[q_head]
                q_head += 1
                if overlap_mode == "independent":
                    continue
                tx_u, us_u, ue_u = ordered_pks[u_idx]
                if ue_u <= 0:
                    continue
                for v_idx in range(n_pk_tot):
                    if visited_pk[v_idx]:
                        continue
                    tx_v, us_v, ue_v = ordered_pks[v_idx]
                    if ue_v <= 0:
                        continue
                    if tx_u and tx_v and tx_u != tx_v:
                        continue
                    _sp_ov = (steric_gap_nt + 1) if steric_gap_nt > 0 else 0
                    ov_uv = (
                        (us_u == us_v and ue_u == ue_v)
                        if overlap_mode == "exact_coordinate_only"
                        else (max(us_u, us_v) <= min(ue_u, ue_v) + _sp_ov)
                    )
                    if ov_uv:
                        visited_pk[v_idx] = True
                        comp_q.append(v_idx)
            pk_ov_comps.append([ordered_pks[ii] for ii in sorted(comp_q)])
            comp_load_memo.append({(): (0.0, 0.0)})
        if len(pk_ov_comps) <= 1:
            use_comp_additive_decomp = False

    def _eval_subset_surv_pair(retained_pks: list[tuple[str, int, int]]) -> tuple[float, float]:
        if not retained_pks:
            return 1.0, 1.0
        tup_key = tuple(sorted(retained_pks))
        cached_pair = subset_surv_memo.get(tup_key)
        if cached_pair is not None:
            return cached_pair
        if use_comp_additive_decomp:
            ret_set = set(tup_key)
            la_tot = 0.0
            lb_tot = 0.0
            ok_decomp = True
            for q_idx, c_pks in enumerate(pk_ov_comps):
                sub_c = tuple(pk for pk in c_pks if pk in ret_set)
                if not sub_c:
                    continue
                cm_q = comp_load_memo[q_idx]
                if sub_c not in cm_q:
                    sa_c, sb_c = _eval_subset_surv_pair_uncached(sub_c)
                    if sa_c > min_cap_floor_comp and sb_c > min_cap_floor_comp:
                        cm_q[sub_c] = (-math.log2(sa_c), -math.log2(sb_c))
                    else:
                        cm_q[sub_c] = None
                pair_c = cm_q[sub_c]
                if pair_c is None:
                    ok_decomp = False
                    break
                la_tot += pair_c[0]
                lb_tot += pair_c[1]
            if ok_decomp:
                res_pair = (math.pow(2.0, -min(4.5, max(0.0, la_tot))), math.pow(2.0, -min(4.5, max(0.0, lb_tot))))
                subset_surv_memo[tup_key] = res_pair
                return res_pair
        res_pair = _eval_subset_surv_pair_uncached(tup_key)
        subset_surv_memo[tup_key] = res_pair
        return res_pair

    if k_amb <= 1:
        # With <=1 partial-retention site, the probability distribution over site subsets is uniquely fixed by marginals!
        return {
            "minLog2FC": mid_lfc,
            "maxLog2FC": mid_lfc,
            "nestedSharedLog2FC": mid_lfc,
            "dispersedSharedLog2FC": mid_lfc,
            "ambiguousPhysicalSiteCount": k_amb,
            "totalPhysicalSiteCount": len(ordered_pks),
            "hasOverlappingAmbiguousSites": False,
            "maxPairwiseFrechetWidth": round(max_fw, 8),
            "boundGuarantee": "exact_unique_configuration",
            "certifiedGlobalBounds": True,
            "minIsoformProfiles": None,
            "maxIsoformProfiles": None,
        }

    is_baseline_calibrated_kinetic = (
        survival_formula == "coupled_steady_state_kinetic"
        and _ec.parse_coupled_kinetic_calibration_mode(coupled_kinetic_calibration_mode) == "baseline_calibrated"
    )
    exact_lp_guarantee_code = (
        "exact_calibrated_survival_ratio_lp" if is_baseline_calibrated_kinetic else "exact_charnes_cooper_lfp"
    )

    # Fast exact check for genes whose per-site activities & efficacies are completely unchanged between State A and State B
    all_sites_unchanged = len(map_a) == len(map_b) and all(
        (uk in map_a)
        and (uk in map_b)
        and abs(map_a[uk][4] - map_b[uk][4]) <= 1e-13
        and abs(map_a[uk][5] - map_b[uk][5]) <= 1e-13
        and (map_a[uk][7] == map_b[uk][7])
        for uk in union_keys
    )
    if all_sites_unchanged and abs(mid_lfc - tf_lfc_offset) <= 1e-12:
        return {
            "minLog2FC": mid_lfc,
            "maxLog2FC": mid_lfc,
            "nestedSharedLog2FC": mid_lfc,
            "dispersedSharedLog2FC": mid_lfc,
            "ambiguousPhysicalSiteCount": k_amb,
            "totalPhysicalSiteCount": len(ordered_pks),
            "hasOverlappingAmbiguousSites": has_overlapping_ambig,
            "maxPairwiseFrechetWidth": round(max_fw, 8),
            "boundGuarantee": (
                exact_lp_guarantee_code
                if k_amb <= max_exact_ambiguous_sites
                else "sampled_shared_configurations_range_only"
            ),
            "certifiedGlobalBounds": bool(k_amb <= max_exact_ambiguous_sites),
            "minIsoformProfiles": None,
            "maxIsoformProfiles": None,
        }

    # Build helper to evaluate ANY shared mixture `[(weight, list_of_retained_pks), ...]` on BOTH S_A(p) and S_B(p).
    # Under `coupled_steady_state_kinetic` + `baseline_calibrated` (`M_{A,c} = M_A * p_c`), post/pre expression ratio is
    # `sum_c p_c * (S_{B,c} / S_{A,c})` (linear in `p_c`), NOT `(sum_c p_c * S_{B,c}) / (sum_c p_c * S_{A,c})`!
    def _eval_shared_mixture_lfc(pk_specs: list[tuple[float, list[tuple[str, int, int]]]]) -> float:
        pos_w = math.fsum(w for w, _pl in pk_specs)
        unrep = max(0.0, 1.0 - pos_w)
        if is_baseline_calibrated_kinetic:
            ratio_sum = unrep
            for w_s, pks_s in pk_specs:
                if w_s <= 1e-13:
                    continue
                sa_m, sb_m = _eval_subset_surv_pair(pks_s)
                ratio_sum += w_s * (sb_m / max(1e-15, sa_m))
            return math.log2(max(1e-12, ratio_sum)) + tf_lfc_offset
        sa_sum = unrep
        sb_sum = unrep
        for w_s, pks_s in pk_specs:
            if w_s <= 1e-13:
                continue
            sa_m, sb_m = _eval_subset_surv_pair(pks_s)
            sa_sum += w_s * sa_m
            sb_sum += w_s * sb_m
        return math.log2(max(1e-12, sb_sum) / max(1e-12, sa_sum)) + tf_lfc_offset

    # Canonical nested shared mixture
    u_levels = sorted({round(phys_u[pk], 11) for pk in ordered_pks if phys_u[pk] > 1e-12})
    nested_pk_specs: list[tuple[float, list[tuple[str, int, int]]]] = []
    prev_lv = 0.0
    for lv in u_levels:
        wd = lv - prev_lv
        prev_lv = lv
        if wd > 1e-12:
            nested_pk_specs.append((wd, [pk for pk in ordered_pks if phys_u[pk] >= lv - 1e-10]))
    lfc_nested_shared = _eval_shared_mixture_lfc(nested_pk_specs) if nested_pk_specs else mid_lfc

    # Shared dispersed mixture (built once from average State A/B site loads and applied identically to S_A and S_B!)
    single_pk_survs: dict[tuple[str, int, int], tuple[float, float]] = {}
    pk_loads_avg: list[float] = []
    for pk in ordered_pks:
        sa_1, sb_1 = _eval_subset_surv_pair([pk])
        single_pk_survs[pk] = (sa_1, sb_1)
        pk_loads_avg.append(0.5 * ((1.0 - sa_1) + (1.0 - sb_1)))
    disp_idx_specs, _ = _build_dispersed_gene_subpopulations(
        ordered_pks,
        [phys_u[pk] for pk in ordered_pks],
        pk_loads_avg,
    )
    disp_pk_specs = [(w_d, [ordered_pks[idx_p] for idx_p in j_d]) for w_d, j_d in disp_idx_specs]
    lfc_disp_shared = _eval_shared_mixture_lfc(disp_pk_specs) if disp_pk_specs else mid_lfc

    if k_amb <= max_exact_ambiguous_sites:
        n_sub = 1 << k_amb
        sa_vec = [0.0] * n_sub
        sb_vec = [0.0] * n_sub
        min_cap_floor = math.pow(2.0, -4.499)
        can_use_additive_bitmask_dp = (
            not always_pks
            and not has_overlapping_ambig
            and close_site_mode != "proximate_cooperative"
            and survival_formula == "additive_log_efficacy"
            and all(
                single_pk_survs[pk][0] > min_cap_floor and single_pk_survs[pk][1] > min_cap_floor
                for pk in ambig_pks
            )
        )
        if can_use_additive_bitmask_dp:
            la_bits = [-math.log2(max(1e-15, single_pk_survs[pk][0])) for pk in ambig_pks]
            lb_bits = [-math.log2(max(1e-15, single_pk_survs[pk][1])) for pk in ambig_pks]
            sum_la = [0.0] * n_sub
            sum_lb = [0.0] * n_sub
            sa_vec[0] = 1.0
            sb_vec[0] = 1.0
            for mask in range(1, n_sub):
                lsb = mask & -mask
                j_bit = lsb.bit_length() - 1
                prev_m = mask ^ lsb
                la_m = sum_la[prev_m] + la_bits[j_bit]
                lb_m = sum_lb[prev_m] + lb_bits[j_bit]
                sum_la[mask] = la_m
                sum_lb[mask] = lb_m
                sa_vec[mask] = math.pow(2.0, -min(4.5, max(0.0, la_m)))
                sb_vec[mask] = math.pow(2.0, -min(4.5, max(0.0, lb_m)))
        else:
            for mask in range(n_sub):
                ret_pks = list(always_pks)
                for j_bit in range(k_amb):
                    if (mask >> j_bit) & 1:
                        ret_pks.append(ambig_pks[j_bit])
                sa_m, sb_m = _eval_subset_surv_pair(ret_pks)
                sa_vec[mask] = sa_m
                sb_vec[mask] = sb_m

        u_amb = [phys_u[pk] for pk in ambig_pks]
        r_cal_vec = [sb_vec[m] / max(1e-15, sa_vec[m]) for m in range(n_sub)]
        if k_amb == 2:
            # Exact closed-form global optimum on `p_11 in [max(0, u0+u1-1), min(u0, u1)]`:
            # - Linear in `p_11` (`sum_m p_m * (S_B,m / S_A,m)`) when `is_baseline_calibrated_kinetic`
            # - Monotonic linear-fractional in `p_11` (`(sum_m p_m * S_B,m) / (sum_m p_m * S_A,m)`) otherwise!
            u0_a, u1_a = u_amb[0], u_amb[1]
            x_lo = max(0.0, u0_a + u1_a - 1.0)
            x_hi = min(u0_a, u1_a)
            p_lo_v = [max(0.0, 1.0 - u0_a - u1_a + x_lo), max(0.0, u0_a - x_lo), max(0.0, u1_a - x_lo), x_lo]
            p_hi_v = [max(0.0, 1.0 - u0_a - u1_a + x_hi), max(0.0, u0_a - x_hi), max(0.0, u1_a - x_hi), x_hi]
            if is_baseline_calibrated_kinetic:
                r_lo_v = math.fsum(r_cal_vec[m] * p_lo_v[m] for m in range(4))
                r_hi_v = math.fsum(r_cal_vec[m] * p_hi_v[m] for m in range(4))
            else:
                r_lo_v = math.fsum(sb_vec[m] * p_lo_v[m] for m in range(4)) / max(1e-12, math.fsum(sa_vec[m] * p_lo_v[m] for m in range(4)))
                r_hi_v = math.fsum(sb_vec[m] * p_hi_v[m] for m in range(4)) / max(1e-12, math.fsum(sa_vec[m] * p_hi_v[m] for m in range(4)))
            if r_lo_v <= r_hi_v:
                y_min, y_max = p_lo_v, p_hi_v
            else:
                y_min, y_max = p_hi_v, p_lo_v
            cert_min, cert_max = True, True
        elif is_baseline_calibrated_kinetic:
            # Exact standard simplex LP for `sum_m p_m * (S_{B,m} / S_{A,m})` subject to `sum_m p_m = 1` and marginals `u_j`!
            eq_rows_lp: list[list[float]] = []
            for j_bit in range(k_amb):
                eq_rows_lp.append([1.0 if ((mask >> j_bit) & 1) else 0.0 for mask in range(n_sub)])
            eq_rows_lp.append([1.0] * n_sub)
            rhs_lp = list(u_amb) + [1.0]
            y_min, _r_min, cert_min = _solve_lp_equalities_nonneg_simplex(eq_rows_lp, rhs_lp, r_cal_vec, maximize=False)
            y_max, _r_max, cert_max = _solve_lp_equalities_nonneg_simplex(eq_rows_lp, rhs_lp, r_cal_vec, maximize=True)
        else:
            eq_rows_lfp: list[list[float]] = []
            for j_bit in range(k_amb):
                uj = u_amb[j_bit]
                eq_rows_lfp.append([((1.0 - uj) if ((mask >> j_bit) & 1) else (-uj)) for mask in range(n_sub)])
            eq_rows_lfp.append(list(sa_vec))
            rhs_lfp = [0.0] * k_amb + [1.0]

            y_min, _r_min, cert_min = _solve_lp_equalities_nonneg_simplex(eq_rows_lfp, rhs_lfp, sb_vec, maximize=False)
            y_max, _r_max, cert_max = _solve_lp_equalities_nonneg_simplex(eq_rows_lfp, rhs_lfp, sb_vec, maximize=True)

        def _y_to_iso_profiles(y_vec: list[float] | None, tag_prefix: str) -> tuple[list[dict[str, Any]] | None, float | None, bool]:
            if y_vec is None:
                return None, None, False
            t_sum = math.fsum(max(0.0, v) for v in y_vec)
            if t_sum <= 1e-12:
                return None, None, False
            p_vec = [max(0.0, v) / t_sum for v in y_vec]
            marg_err = max(
                abs(math.fsum(p_vec[m] for m in range(n_sub) if (m >> j_bit) & 1) - u_amb[j_bit])
                for j_bit in range(k_amb)
            )
            if marg_err > 1e-6:
                return None, None, False
            if is_baseline_calibrated_kinetic:
                ratio_p = math.fsum(r_cal_vec[m] * p_vec[m] for m in range(n_sub))
                lfc_p = math.log2(max(1e-12, ratio_p)) + tf_lfc_offset
            else:
                sa_p = math.fsum(sa_vec[m] * p_vec[m] for m in range(n_sub))
                sb_p = math.fsum(sb_vec[m] * p_vec[m] for m in range(n_sub))
                lfc_p = math.log2(max(1e-12, sb_p) / max(1e-12, sa_p)) + tf_lfc_offset

            # Build explicit synthetic utrIsoformProfiles representation ONLY when all retained sites have positive coordinates
            can_represent_coords = all(pk[2] > 0 for pk in ordered_pks)
            iso_list: list[dict[str, Any]] | None = [] if can_represent_coords else None
            if iso_list is not None:
                for m_idx, pm in enumerate(p_vec):
                    if pm <= 1e-11:
                        continue
                    ivs: list[tuple[int, int]] = []
                    tx_seen = ""
                    for pk_f in always_pks:
                        tx_f, us_f, ue_f = phys_coords[pk_f]
                        ivs.append((us_f, ue_f))
                        if tx_f and not tx_seen:
                            tx_seen = tx_f
                    for j_bit in range(k_amb):
                        if (m_idx >> j_bit) & 1:
                            tx_a, us_a, ue_a = phys_coords[ambig_pks[j_bit]]
                            ivs.append((us_a, ue_a))
                            if tx_a and not tx_seen:
                                tx_seen = tx_a
                    ivs_sorted = sorted(set(ivs))
                    coord_strs = [f"{us_i}-{ue_i}" for us_i, ue_i in ivs_sorted]
                    iso_list.append(
                        {
                            "transcriptId": f"{tag_prefix}_{m_idx}",
                            "isoformType": "ale",
                            "expressionShare": pm,
                            "utrLengthNt": max((iv[1] for iv in ivs_sorted), default=0),
                            "siteCoordinates": coord_strs,
                        }
                    )
            return iso_list, lfc_p, True

        iso_min_prof, lfc_lp_min, ok_min = _y_to_iso_profiles(y_min, "lfp_min")
        iso_max_prof, lfc_lp_max, ok_max = _y_to_iso_profiles(y_max, "lfp_max")
        if ok_min and ok_max and lfc_lp_min is not None and lfc_lp_max is not None and cert_min and cert_max:
            cand_vals = [mid_lfc, lfc_nested_shared, lfc_disp_shared, lfc_lp_min, lfc_lp_max]
            return {
                "minLog2FC": min(cand_vals),
                "maxLog2FC": max(cand_vals),
                "nestedSharedLog2FC": lfc_nested_shared,
                "dispersedSharedLog2FC": lfc_disp_shared,
                "ambiguousPhysicalSiteCount": k_amb,
                "totalPhysicalSiteCount": len(ordered_pks),
                "hasOverlappingAmbiguousSites": has_overlapping_ambig,
                "maxPairwiseFrechetWidth": round(max_fw, 8),
                "boundGuarantee": exact_lp_guarantee_code,
                "certifiedGlobalBounds": True,
                "minIsoformProfiles": iso_min_prof,
                "maxIsoformProfiles": iso_max_prof,
                "ambiguousSiteKeys": ambig_pks,
                "alwaysSiteKeys": always_pks,
                "ambiguousSiteAvailabilities": u_amb,
                "physCoords": phys_coords,
            }

    # Large-gene fallback (`K_amb > 8` or uncertified): evaluate multiple valid shared mixtures without claiming global robustness!
    pk_loads_a: list[float] = []
    pk_loads_b: list[float] = []
    pk_loads_signed: list[float] = []
    for pk in ordered_pks:
        sa_1, sb_1 = _eval_subset_surv_pair([pk])
        la_1 = 1.0 - sa_1
        lb_1 = 1.0 - sb_1
        pk_loads_a.append(la_1)
        pk_loads_b.append(lb_1)
        pk_loads_signed.append(max(0.0, lb_1 - la_1))
    pk_loads_derep = [max(0.0, pk_loads_a[i] - pk_loads_b[i]) for i in range(len(ordered_pks))]

    sampled_lfcs = [mid_lfc, lfc_nested_shared, lfc_disp_shared]
    for ld_vec in (pk_loads_a, pk_loads_b, pk_loads_signed, pk_loads_derep):
        sp_idx, _ = _build_dispersed_gene_subpopulations(
            ordered_pks, [phys_u[pk] for pk in ordered_pks], ld_vec
        )
        if sp_idx:
            sampled_lfcs.append(
                _eval_shared_mixture_lfc([(w_s, [ordered_pks[idx_p] for idx_p in j_s]) for w_s, j_s in sp_idx])
            )

    return {
        "minLog2FC": min(sampled_lfcs),
        "maxLog2FC": max(sampled_lfcs),
        "nestedSharedLog2FC": lfc_nested_shared,
        "dispersedSharedLog2FC": lfc_disp_shared,
        "ambiguousPhysicalSiteCount": k_amb,
        "totalPhysicalSiteCount": len(ordered_pks),
        "hasOverlappingAmbiguousSites": has_overlapping_ambig,
        "maxPairwiseFrechetWidth": round(max_fw, 8),
        "boundGuarantee": "sampled_shared_configurations_range_only",
        "certifiedGlobalBounds": False,
        "minIsoformProfiles": None,
        "maxIsoformProfiles": None,
        "ambiguousSiteKeys": ambig_pks,
        "alwaysSiteKeys": always_pks,
        "ambiguousSiteAvailabilities": [phys_u[pk] for pk in ambig_pks],
        "physCoords": phys_coords,
    }


def _eval_fractional_clique_box_bounds(
    c_vals: list[float],
    z_lo: list[float],
    z_hi: list[float],
) -> tuple[float, float]:
    """Exact global `[min, max]` of `(sum_i c_i z_i) / (1 + sum_i z_i)` over box `z_i in [z_lo[i], z_hi[i]]` (`c_i >= 0`)."""
    n_q = len(c_vals)
    if n_q == 0:
        return 0.0, 0.0
    order = sorted(range(n_q), key=lambda i: c_vals[i])
    # Global max sets suffix `(k..n-1)` to `z_hi` and prefix `(0..k-1)` to `z_lo`; global min sets prefix to `z_hi` and suffix to `z_lo`!
    f_min = math.inf
    f_max = -math.inf
    for cut in range(n_q + 1):
        num_hi = 0.0
        den_hi = 1.0
        num_lo = 0.0
        den_lo = 1.0
        for pos, idx in enumerate(order):
            z_for_max = z_hi[idx] if pos >= cut else z_lo[idx]
            z_for_min = z_hi[idx] if pos < cut else z_lo[idx]
            num_hi += c_vals[idx] * z_for_max
            den_hi += z_for_max
            num_lo += c_vals[idx] * z_for_min
            den_lo += z_for_min
        v_hi = num_hi / max(1e-30, den_hi)
        v_lo = num_lo / max(1e-30, den_lo)
        if v_hi > f_max:
            f_max = v_hi
        if v_lo < f_min:
            f_min = v_lo
        if v_hi < f_min:
            f_min = v_hi
        if v_lo > f_max:
            f_max = v_lo
    return max(0.0, f_min), max(0.0, f_max)


def _eval_subpop_survival_interval_from_activity_box(
    items_box: list[tuple[str, int, int, float, float, float, int]],
    *,
    overlap_mode: str,
    steric_gap_nt: int,
    survival_formula: str,
    close_site_mode: str,
) -> tuple[float, float]:
    """Rigorous Moore interval enclosure `[S_min, S_max]` for single-isoform survival over activity box `[z_lo, z_hi]`.

    Each entry in `items_box` is `(tx_m, us_c, ue_c, raw_e, z_lo, z_hi, ugid)`.
    """
    n_it = len(items_box)
    if n_it == 0:
        return 1.0, 1.0
    floor_s = math.pow(2.0, -4.5)
    # Partition items into independent steric components
    comps: list[tuple[list[int], list[int]]] = []
    if overlap_mode == "independent":
        for i in range(n_it):
            comps.append(([i], [0]))
    else:
        unpos_g: dict[int, list[int]] = {}
        pos_tx: dict[str, list[int]] = {}
        for i, (tx_m, _us, ue, _re, _zlo, _zhi, ugid) in enumerate(items_box):
            if ue <= 0:
                if ugid >= 0:
                    unpos_g.setdefault(ugid, []).append(i)
                else:
                    comps.append(([i], [0]))
            else:
                pos_tx.setdefault("", []).append(i)
        for idxs_u in unpos_g.values():
            comps.append((idxs_u, [0] * len(idxs_u)))
        for idxs_t in pos_tx.values():
            if overlap_mode == "exact_coordinate_only":
                by_c: dict[tuple[int, int], list[int]] = {}
                for ii in idxs_t:
                    by_c.setdefault((items_box[ii][1], items_box[ii][2]), []).append(ii)
                for c_l in by_c.values():
                    comps.append((c_l, [0] * len(c_l)))
            else:
                s_start = sorted(idxs_t, key=lambda ii: (items_box[ii][1], items_box[ii][2], ii))
                cur_c = [s_start[0]]
                cur_end = items_box[s_start[0]][2]
                raw_cs: list[list[int]] = []
                eff_box_horizon_nt = resolve_interaction_horizon_nt(steric_gap_nt, close_site_mode)
                for ii in s_start[1:]:
                    if items_box[ii][1] <= cur_end + eff_box_horizon_nt:
                        cur_c.append(ii)
                        if items_box[ii][2] > cur_end:
                            cur_end = items_box[ii][2]
                    else:
                        raw_cs.append(cur_c)
                        cur_c = [ii]
                        cur_end = items_box[ii][2]
                raw_cs.append(cur_c)
                for rc in raw_cs:
                    s_end = sorted(rc, key=lambda ii: (items_box[ii][2], items_box[ii][1], ii))
                    m_c = len(s_end)
                    p_idx: list[int] = []
                    _sp_bx = (steric_gap_nt + 1) if steric_gap_nt > 0 else 0
                    for r1 in range(1, m_c + 1):
                        sr = items_box[s_end[r1 - 1]][1]
                        pr = 0
                        for q1 in range(r1 - 1, 0, -1):
                            if items_box[s_end[q1 - 1]][2] + _sp_bx < sr:
                                pr = q1
                                break
                        p_idx.append(pr)
                    comps.append((s_end, p_idx))

    th_lo = [0.0] * n_it
    th_hi = [0.0] * n_it
    l_min = 0.0
    l_max = 0.0
    mult_s_min = 1.0
    mult_s_max = 1.0
    rate_min = 0.0
    rate_max = 0.0

    for c_idxs, p_idx in comps:
        m_c = len(c_idxs)
        zlo_c = [max(0.0, items_box[ii][4]) for ii in c_idxs]
        zhi_c = [max(zlo_c[k], items_box[ii][5]) for k, ii in enumerate(c_idxs)]
        re_c = [max(0.0, float(items_box[ii][3])) for ii in c_idxs]
        is_clique = all(p == 0 for p in p_idx)
        if is_clique:
            sum_zlo = math.fsum(zlo_c)
            sum_zhi = math.fsum(zhi_c)
            for k, ii in enumerate(c_idxs):
                th_lo[ii] = zlo_c[k] / (1.0 + zlo_c[k] + (sum_zhi - zhi_c[k]))
                th_hi[ii] = zhi_c[k] / (1.0 + zhi_c[k] + (sum_zlo - zlo_c[k]))
            if survival_formula == "multiplicative_destabilization":
                alp_c = [1.0 - math.pow(2.0, -min(4.5, e_v)) for e_v in re_c]
                loss_lo, loss_hi = _eval_fractional_clique_box_bounds(alp_c, zlo_c, zhi_c)
                mult_s_min *= max(0.0, 1.0 - min(1.0, loss_hi))
                mult_s_max *= max(0.0, 1.0 - min(1.0, loss_lo))
            elif survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}:
                kc_c = [math.pow(2.0, min(4.5, e_v)) - 1.0 for e_v in re_c]
                r_lo, r_hi = _eval_fractional_clique_box_bounds(kc_c, zlo_c, zhi_c)
                rate_min += r_lo
                rate_max += r_hi
            else:
                e_lo, e_hi = _eval_fractional_clique_box_bounds(re_c, zlo_c, zhi_c)
                l_min += e_lo
                l_max += e_hi
        else:
            # Positive-polynomial monotonicity of 1D transfer matrix (`omega >= 0` => `Z(z_lo) <= Z(z) <= Z(z_hi)`, `B-02`)
            if close_site_mode in COOPERATIVE_CLOSE_SITE_MODES:
                spans_b = [(int(items_box[ii][1]), int(items_box[ii][2])) for ii in c_idxs]
                lnz_lo, th_v_lo, _, _ = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                    spans_b, zlo_c, steric_gap_nt=steric_gap_nt, close_site_mode=close_site_mode, compute_cov=False
                )
                lnz_hi, th_v_hi, _, _ = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                    spans_b, zhi_c, steric_gap_nt=steric_gap_nt, close_site_mode=close_site_mode, compute_cov=False
                )
                scale_lo_over_hi = math.exp(min(0.0, lnz_lo - lnz_hi))
                scale_hi_over_lo = math.exp(min(50.0, lnz_hi - lnz_lo))
                for k, ii in enumerate(c_idxs):
                    t_min_k = th_v_lo[k] * scale_lo_over_hi if zlo_c[k] > 0.0 else 0.0
                    t_max_k = min(1.0, th_v_hi[k] * scale_hi_over_lo) if zhi_c[k] > 0.0 else 0.0
                    th_lo[ii] = max(0.0, min(1.0, t_min_k))
                    th_hi[ii] = max(th_lo[ii], min(1.0, t_max_k))
                    if survival_formula == "multiplicative_destabilization":
                        ak = 1.0 - math.pow(2.0, -min(4.5, re_c[k]))
                        mult_s_min *= max(0.0, 1.0 - ak * th_hi[ii])
                        mult_s_max *= max(0.0, 1.0 - ak * th_lo[ii])
                    elif survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}:
                        kk = math.pow(2.0, min(4.5, re_c[k])) - 1.0
                        rate_min += kk * th_lo[ii]
                        rate_max += kk * th_hi[ii]
                    else:
                        l_min += re_c[k] * th_lo[ii]
                        l_max += re_c[k] * th_hi[ii]
            else:
                lnz_lo, _ = _ec._eval_interval_dp_lnz_and_occupancies(p_idx, zlo_c)
                lnz_hi, _ = _ec._eval_interval_dp_lnz_and_occupancies(p_idx, zhi_c)
                for k, ii in enumerate(c_idxs):
                    ba_lo = _ec._interval_dp_marginal_ratio_ba(p_idx, zlo_c, k)
                    ba_hi = _ec._interval_dp_marginal_ratio_ba(p_idx, zhi_c, k)
                    t_min_k = zlo_c[k] * ba_lo * math.exp(min(0.0, lnz_lo - lnz_hi)) if zlo_c[k] > 0.0 else 0.0
                    t_max_k = min(1.0, zhi_c[k] * ba_hi * math.exp(min(50.0, lnz_hi - lnz_lo))) if zhi_c[k] > 0.0 else 0.0
                    th_lo[ii] = max(0.0, min(1.0, t_min_k))
                    th_hi[ii] = max(th_lo[ii], min(1.0, t_max_k))
                    if survival_formula == "multiplicative_destabilization":
                        ak = 1.0 - math.pow(2.0, -min(4.5, re_c[k]))
                        mult_s_min *= max(0.0, 1.0 - ak * th_hi[ii])
                        mult_s_max *= max(0.0, 1.0 - ak * th_lo[ii])
                    elif survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}:
                        kk = math.pow(2.0, min(4.5, re_c[k])) - 1.0
                        rate_min += kk * th_lo[ii]
                        rate_max += kk * th_hi[ii]
                    else:
                        l_min += re_c[k] * th_lo[ii]
                        l_max += re_c[k] * th_hi[ii]

    coop_lo = 0.0
    coop_hi = 0.0
    if close_site_mode in COOPERATIVE_CLOSE_SITE_MODES and n_it >= 2:
        coop_fac_b = COOP_CATALYTIC_BURST_PROXIMATE if close_site_mode == "proximate_cooperative" else COOP_CATALYTIC_BURST_BOLTZMANN
        for ia in range(n_it):
            if items_box[ia][2] <= 0 or th_hi[ia] <= 0.0:
                continue
            for ib in range(ia + 1, n_it):
                if items_box[ib][2] <= 0 or th_hi[ib] <= 0.0:
                    continue
                gap_nt = max(items_box[ia][1], items_box[ib][1]) - min(items_box[ia][2], items_box[ib][2]) - 1
                if 8 <= gap_nt <= 35:
                    fac_ab = coop_fac_b * (max(0.0, items_box[ia][3]) + max(0.0, items_box[ib][3]))
                    coop_hi += fac_ab * min(th_hi[ia], th_hi[ib])

    if survival_formula == "multiplicative_destabilization":
        s_lo = max(floor_s, min(1.0, mult_s_min * (math.pow(2.0, -min(4.5, coop_hi)) if coop_hi > 0.0 else 1.0)))
        s_hi = max(s_lo, min(1.0, mult_s_max * (math.pow(2.0, -min(4.5, coop_lo)) if coop_lo > 0.0 else 1.0)))
        return s_lo, s_hi
    if survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}:
        r_lo_tot = rate_min + (math.pow(2.0, min(4.5, coop_lo)) - 1.0 if coop_lo > 0.0 else 0.0)
        r_hi_tot = rate_max + (math.pow(2.0, min(4.5, coop_hi)) - 1.0 if coop_hi > 0.0 else 0.0)
        s_lo = max(floor_s, min(1.0, 1.0 / (1.0 + max(0.0, r_hi_tot))))
        s_hi = max(s_lo, min(1.0, 1.0 / (1.0 + max(0.0, r_lo_tot))))
        return s_lo, s_hi
    s_lo = math.pow(2.0, -min(4.5, max(0.0, l_max + coop_hi)))
    s_hi = max(s_lo, math.pow(2.0, -min(4.5, max(0.0, l_min + coop_lo))))
    return s_lo, s_hi


def _solve_general_linear_system(mat: list[list[float]], rhs: list[float]) -> list[float] | None:
    """Solve `mat * x = rhs` with partial pivoting (NumPy fast path for `n >= 32` + pure-Python fast path for small `n`)."""
    n = len(rhs)
    if n == 0:
        return []
    if n >= 32 and _ec.HAS_NUMPY:
        try:
            sol = _ec.np.linalg.solve(_ec.np.asarray(mat, dtype=_ec.np.float64), _ec.np.asarray(rhs, dtype=_ec.np.float64))
            out = sol.tolist()
            return out if all(math.isfinite(v) for v in out) else None
        except Exception:  # pragma: no cover
            pass
    aug = [list(mat[i]) + [float(rhs[i])] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) <= 1e-30:
            return None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = 1.0 / aug[col][col]
        row_c = aug[col]
        for r in range(col + 1, n):
            fac = aug[r][col] * inv_p
            if fac != 0.0:
                row_r = aug[r]
                row_r[col] = 0.0
                for c in range(col + 1, n + 1):
                    row_r[c] -= fac * row_c[c]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s_v = aug[i][n] - math.fsum(aug[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s_v / aug[i][i]
        if not math.isfinite(x[i]):
            return None
    return x


def _invert_small_dense_matrix(mat: list[list[float]]) -> list[list[float]] | None:
    """Compute approximate numerical inverse `R ≈ mat^{-1}` for Krawczyk interval contraction."""
    n = len(mat)
    if n == 0:
        return []
    if n >= 32 and _ec.HAS_NUMPY:
        try:
            inv_np = _ec.np.linalg.inv(_ec.np.asarray(mat, dtype=_ec.np.float64))
            inv_l = inv_np.tolist()
            if all(all(math.isfinite(v) for v in row) for row in inv_l):
                return inv_l
        except Exception:  # pragma: no cover
            pass
    aug = [list(mat[i]) + [1.0 if j == i else 0.0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) <= 1e-30:
            return None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = 1.0 / aug[col][col]
        for c in range(col, 2 * n):
            aug[col][c] *= inv_p
        row_c = aug[col]
        for r in range(n):
            if r == col:
                continue
            fac = aug[r][col]
            if fac != 0.0:
                row_r = aug[r]
                row_r[col] = 0.0
                for c in range(col + 1, 2 * n):
                    row_r[c] -= fac * row_c[c]
    inv_out = [row[n:] for row in aug]
    return inv_out if all(all(math.isfinite(v) for v in row) for row in inv_out) else None


def _interval_mul_pair(a_lo: float, a_hi: float, b_lo: float, b_hi: float) -> tuple[float, float]:
    p1 = a_lo * b_lo
    p2 = a_lo * b_hi
    p3 = a_hi * b_lo
    p4 = a_hi * b_hi
    return min(p1, p2, p3, p4), max(p1, p2, p3, p4)


def _evaluate_1d_coupled_kinetic_2site_krawczyk_bounds(
    g_sym: str,
    res_iso: dict[str, Any],
    snap_a: dict[str, Any],
    snap_b: dict[str, Any],
    *,
    tf_lfc_offset: float = 0.0,
    max_inner_newton_iters: int = 28,
) -> dict[str, Any]:
    """Rigorous 1D coupled steady-state `(f, M)` Krawczyk interval branch-and-bound + exact interior search (Reviewer Item 2).

    Applies regardless of whether the 2 ambiguous sites overlap or are non-overlapping distant sites, because under
    `coupled_steady_state_kinetic`, co-occurrence `p_11` alters per-isoform survival `S_{g,m}`, which alters surviving
    target concentrations `M_{g,m}` in AGO2 mass conservation and feeds back into free guide levels `f`!
    """
    ambig_pks: list[tuple[str, int, int]] = list(res_iso.get("ambiguousSiteKeys") or [])
    always_pks_set = set(res_iso.get("alwaysSiteKeys") or [])
    u_amb: list[float] = list(res_iso.get("ambiguousSiteAvailabilities") or [])
    u0, u1 = float(u_amb[0]), float(u_amb[1])
    x_min = max(0.0, u0 + u1 - 1.0)
    x_max = min(u0, u1)
    pk0, pk1 = ambig_pks[0], ambig_pks[1]
    ov_mode = str(snap_b["eff_overlap_mode"])
    st_gap = int(snap_b["eff_steric_gap_nt"])
    cs_mode = str(snap_b["eff_close_site_mode"])
    horizon_gap = resolve_interaction_horizon_nt(st_gap, cs_mode)
    cal_mode = str(snap_b.get("eff_cal_mode") or DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE)
    floor_s = math.pow(2.0, -4.5)
    inv_floor_s = math.pow(2.0, 4.5)

    def _p_vec_k(xv: float) -> tuple[float, float, float, float]:
        return (
            max(0.0, 1.0 - u0 - u1 + xv),
            max(0.0, u0 - xv),
            max(0.0, u1 - xv),
            max(0.0, xv),
        )

    def _partition_subpop_steric_comps(
        site_items: list[tuple[str, int, int, float, float, int, int]],
        collapse_tx: bool,
    ) -> list[tuple[list[tuple[int, float, float]], list[int], bool]]:
        """Group `(tx, us, ue, raw_e, ka, ugid, kidx)` into steric components `([(kidx_or_rid, ka, kappa, f_ext), ...], pred_idx, is_clique)`."""
        n_s = len(site_items)
        if n_s == 0:
            return []
        raw_groups: list[tuple[list[int], list[int]]] = []
        if ov_mode == "independent":
            for i in range(n_s):
                raw_groups.append(([i], [0]))
        else:
            unpos_map: dict[int, list[int]] = {}
            pos_by_tx: dict[str, list[int]] = {}
            for i, (tx_m, _us, ue, _re, _ka, ugid, _ki) in enumerate(site_items):
                if ue <= 0:
                    if ugid >= 0:
                        unpos_map.setdefault(ugid, []).append(i)
                    else:
                        raw_groups.append(([i], [0]))
                else:
                    txk = "" if collapse_tx else (tx_m.split(".", 1)[0] if tx_m else "")
                    pos_by_tx.setdefault(txk, []).append(i)
            non_empty_txs = [tk for tk in pos_by_tx if tk]
            if not collapse_tx and len(non_empty_txs) == 1 and "" in pos_by_tx:
                pos_by_tx[non_empty_txs[0]].extend(pos_by_tx.pop(""))
            for idxs_u in unpos_map.values():
                raw_groups.append((idxs_u, [0] * len(idxs_u)))
            for idxs_t in pos_by_tx.values():
                if ov_mode == "exact_coordinate_only":
                    by_c: dict[tuple[int, int], list[int]] = {}
                    for ii in idxs_t:
                        by_c.setdefault((site_items[ii][1], site_items[ii][2]), []).append(ii)
                    for c_l in by_c.values():
                        raw_groups.append((c_l, [0] * len(c_l)))
                else:
                    s_st = sorted(idxs_t, key=lambda ii: (site_items[ii][1], site_items[ii][2], ii))
                    cur_c = [s_st[0]]
                    cur_end = site_items[s_st[0]][2]
                    rcs: list[list[int]] = []
                    for ii in s_st[1:]:
                        if site_items[ii][1] <= cur_end + horizon_gap:
                            cur_c.append(ii)
                            if site_items[ii][2] > cur_end:
                                cur_end = site_items[ii][2]
                        else:
                            rcs.append(cur_c)
                            cur_c = [ii]
                            cur_end = site_items[ii][2]
                    rcs.append(cur_c)
                    for rc in rcs:
                        s_en = sorted(rc, key=lambda ii: (site_items[ii][2], site_items[ii][1], ii))
                        mc = len(s_en)
                        p_idx: list[int] = []
                        for r1 in range(1, mc + 1):
                            sr = site_items[s_en[r1 - 1]][1]
                            pr = 0
                            for q1 in range(r1 - 1, 0, -1):
                                if site_items[s_en[q1 - 1]][2] + st_gap < sr:
                                    pr = q1
                                    break
                            p_idx.append(pr)
                        raw_groups.append((s_en, p_idx))
        out_comps: list[tuple[list[tuple[int, float, float]], list[int], bool, list[tuple[int, int]]]] = []
        for c_idxs, p_idx in raw_groups:
            entries_c = [
                (
                    site_items[ii][6],
                    float(site_items[ii][4]),
                    math.pow(2.0, min(4.5, max(0.0, float(site_items[ii][3])))) - 1.0,
                )
                for ii in c_idxs
            ]
            spans_c = [(int(site_items[ii][1]), int(site_items[ii][2])) for ii in c_idxs]
            out_comps.append((entries_c, p_idx, all(p == 0 for p in p_idx), spans_c))
        return out_comps

    def _prepare_kinetic_ctx(snap: dict[str, Any]) -> dict[str, Any]:
        g2i_s: dict[str, int] = snap["g2i"]
        gi_t = g2i_s.get(g_sym, -1)
        recs: list[dict[str, Any]] = snap["active_group_records"]
        m_conc_init: list[float] = snap["m_conc_list"]
        is_base_a = bool(snap.get("is_baseline_state")) and cal_mode == "baseline_calibrated"
        if gi_t < 0:
            return {"empty": True, "is_base_a": is_base_a, "m_gt": 0.0}
        m_gt = float(m_conc_init[gi_t])

        site_locs_s: dict[int, list[tuple[int, int]]] = {}
        for rid, rec in enumerate(recs):
            for spos, gi_s in enumerate(rec["s_gi"]):
                if gi_s >= 0:
                    site_locs_s.setdefault(gi_s, []).append((rid, spos))

        g_site_specs: list[tuple[int, int, str, int, int, float, float, int, int]] = []
        for rid, spos in site_locs_s.get(gi_t, ()):
            rec = recs[rid]
            _gn_m, tx_m, us_m, ue_m, _st_m, _ug_m = rec["s_meta"][spos]
            tx_b = tx_m.split(".", 1)[0] if tx_m else ""
            ugid = rid if (len(rec.get("m_shares") or rec.get("members") or []) > 1 and ue_m <= 0 and ov_mode != "independent") else -1
            if ue_m > 0:
                pk_s = (tx_b, us_m, ue_m)
            elif ugid >= 0:
                pk_s = (tx_b, -(ugid + 1), 0)
            else:
                pk_s = (tx_b, -999999, 0)
            if pk_s == pk0 or (ue_m > 0 and (pk0[1], pk0[2]) == (us_m, ue_m) and (not pk0[0] or pk0[0] == tx_b)):
                bflag = 0
            elif pk_s == pk1 or (ue_m > 0 and (pk1[1], pk1[2]) == (us_m, ue_m) and (not pk1[0] or pk1[0] == tx_b)):
                bflag = 1
            elif pk_s in always_pks_set or any(p[1] == us_m and p[2] == ue_m and ue_m > 0 for p in always_pks_set):
                bflag = -1
            else:
                bflag = -2
            g_site_specs.append((rid, spos, tx_m, us_m, ue_m, float(rec["s_raw_eff"][spos]), float(rec["s_ka"][spos]), ugid, bflag))

        # Connected guide component `K_{g*}` over bipartite `(guide_record <-> expressed_gene)`
        vis_gis: set[int] = {gi_t}
        vis_rids: set[int] = {rid for rid, *_r in g_site_specs}
        q_rids = list(vis_rids)
        hq = 0
        while hq < len(q_rids):
            r_cur = q_rids[hq]
            hq += 1
            for gi_nb in recs[r_cur]["s_gi"]:
                if gi_nb >= 0 and gi_nb not in vis_gis:
                    vis_gis.add(gi_nb)
                    for r_nb, _sp_nb in site_locs_s.get(gi_nb, ()):
                        if r_nb not in vis_rids:
                            vis_rids.add(r_nb)
                            q_rids.append(r_nb)

        k_rids = sorted(vis_rids)
        rid_to_kidx = {rid: i for i, rid in enumerate(k_rids)}
        f_base = [float(recs[rid]["f_free"]) for rid in k_rids]
        f_tots = [float(recs[rid]["f_tot"]) for rid in k_rids]
        u_maxs = [math.log(max(1e-300, ft)) for ft in f_tots]
        u_warm = [min(u_maxs[i], math.log(max(1e-300, f_base[i]))) for i in range(len(k_rids))]
        bg_cap_s = float(snap.get("bg_sink_cap") or 0.0)
        bg_has_pool = [int(recs[rid].get("bg_pool_spos", -1)) >= 0 and bg_cap_s > 0.0 for rid in k_rids]
        cds_mol_s = [float(recs[rid].get("cds_base_mol") or 0.0) for rid in k_rids]
        cds_ka_s = [float(recs[rid].get("cds_ka") or 0.0) for rid in k_rids]

        # Prebuild 4 mask subpopulations on target gene `gi_t`
        mask_comps_4: list[list[tuple[list[tuple[int, float, float]], list[int], bool]]] = []
        mask_ibox_specs_4: list[list[tuple[str, int, int, float, float, int, int]]] = []
        for m_mask in range(4):
            s_items_m: list[tuple[str, int, int, float, float, int, int]] = []
            for rid, _spos, tx_m, us_m, ue_m, re_s, ka_s, ugid, bflag in g_site_specs:
                if bflag == -2 or (bflag == 0 and not (m_mask & 1)) or (bflag == 1 and not (m_mask & 2)):
                    continue
                s_items_m.append((tx_m, us_m, ue_m, re_s, ka_s, ugid, rid_to_kidx[rid]))
            mask_ibox_specs_4.append(s_items_m)
            mask_comps_4.append(_partition_subpop_steric_comps(s_items_m, collapse_tx=True))

        kin_tbl: dict[int, tuple[bool, float, list[tuple[float, float, float, list[int]]]]] = snap.get("kinetic_subpop_table") or {}
        cached_gene_subpops: dict[int, list[tuple[float, list[tuple[list[tuple[int, float, float]], list[int], bool]], bool]]] | None = snap.get(
            "_cached_kinetic_gene_subpops_by_rid"
        )
        if cached_gene_subpops is None:
            cached_gene_subpops = {}
            for gi_h_all, (has_exp_h, _z0_h, specs_h) in kin_tbl.items():
                g_sites_h = site_locs_s.get(gi_h_all, [])
                if not g_sites_h:
                    continue
                g_sub_l: list[tuple[float, list[tuple[list[tuple[int, float, float]], list[int], bool]], bool]] = []
                for w_h, _sref_h, c_unr_h, jl_h in specs_h:
                    if not jl_h:
                        continue
                    mass_coeff = (m_conc_init[gi_h_all] * w_h) if is_base_a else c_unr_h
                    if mass_coeff <= 0.0:
                        continue
                    s_items_h: list[tuple[str, int, int, float, float, int, int]] = []
                    for j_s in jl_h:
                        rid_h, spos_h = g_sites_h[j_s]
                        rec_h = recs[rid_h]
                        _gnm, txm, usm, uem, _stm, _ugm = rec_h["s_meta"][spos_h]
                        ug_h = rid_h if (len(rec_h.get("m_shares") or rec_h.get("members") or []) > 1 and uem <= 0 and ov_mode != "independent") else -1
                        s_items_h.append((txm, usm, uem, float(rec_h["s_raw_eff"][spos_h]), float(rec_h["s_ka"][spos_h]), ug_h, rid_h))
                    g_sub_l.append((mass_coeff, _partition_subpop_steric_comps(s_items_h, collapse_tx=has_exp_h), not is_base_a))
                if g_sub_l:
                    cached_gene_subpops[gi_h_all] = g_sub_l
            snap["_cached_kinetic_gene_subpops_by_rid"] = cached_gene_subpops

        is_identity_kidx = len(k_rids) == len(recs) and all(k_rids[idx_r] == idx_r for idx_r in range(len(k_rids)))
        bg_subpops: list[tuple[float, list[tuple[list[tuple[int, float, float]], list[int], bool]], bool]] = []
        for gi_h in sorted(vis_gis - {gi_t}):
            g_sub_cached = cached_gene_subpops.get(gi_h)
            if not g_sub_cached:
                continue
            if is_identity_kidx:
                bg_subpops.extend(g_sub_cached)
            else:
                for mass_coeff, comps_rid, sc_flag in g_sub_cached:
                    remapped_comps = [
                        ([(rid_to_kidx[rid_e], ka_e, kap_e) for rid_e, ka_e, kap_e in entries_c], p_idx, is_clq, spans_c)
                        for entries_c, p_idx, is_clq, spans_c in comps_rid
                    ]
                    bg_subpops.append((mass_coeff, remapped_comps, sc_flag))

        return {
            "empty": False,
            "is_base_a": is_base_a,
            "m_gt": m_gt,
            "k_rids": k_rids,
            "f_tots": f_tots,
            "u_maxs": u_maxs,
            "u_warm": u_warm,
            "bg_cap_s": bg_cap_s,
            "bg_has_pool": bg_has_pool,
            "cds_mol_s": cds_mol_s,
            "cds_ka_s": cds_ka_s,
            "mask_comps_4": mask_comps_4,
            "mask_ibox_specs_4": mask_ibox_specs_4,
            "bg_subpops": bg_subpops,
        }

    ctx_ka = _prepare_kinetic_ctx(snap_a)
    ctx_kb = _prepare_kinetic_ctx(snap_b)

    def _eval_subpop_point_and_jac(
        sub_comps: list[tuple[list[tuple[int, float, float]], list[int], bool]],
        f_v: list[float],
        weight_c: float,
        scale_by_survival: bool,
        g_acc: list[float],
        j_acc: list[list[float]] | None,
        *,
        need_unit_psi: bool = False,
    ) -> tuple[float, list[float]]:
        """Evaluate subpopulation survival `S` and accumulate sparse active-guide contributions into `g_acc` & `j_acc`."""
        n_k = len(f_v)
        if not sub_comps:
            return 1.0, ([0.0] * n_k if need_unit_psi else [])
        r_sum = 0.0
        bnd_loc: dict[int, float] = {}
        cov_loc: dict[tuple[int, int], float] | None = {} if j_acc is not None else None
        dr_loc: dict[int, float] | None = {} if (j_acc is not None and scale_by_survival) else None

        for entries_c, p_idx, is_clique, spans_c in sub_comps:
            m_c = len(entries_c)
            if m_c == 1:
                ki0, ka0, kap0 = entries_c[0]
                z0 = ka0 * f_v[ki0]
                dn0 = 1.0 + z0
                th0 = z0 / dn0
                r_sum += kap0 * th0
                bnd_loc[ki0] = bnd_loc.get(ki0, 0.0) + th0
                if cov_loc is not None:
                    var0 = th0 / dn0
                    cov_loc[(ki0, ki0)] = cov_loc.get((ki0, ki0), 0.0) + var0
                    if dr_loc is not None:
                        dr_loc[ki0] = dr_loc.get(ki0, 0.0) + kap0 * var0
            elif cs_mode in COOPERATIVE_CLOSE_SITE_MODES and m_c > 1 and all(ue > 0 for _us, ue in spans_c):
                zs = [ka_e * f_v[ki_e] for ki_e, ka_e, _kap_e in entries_c]
                _lnz, ths, cov_m, adj_pairs = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                    spans_c,
                    zs,
                    steric_gap_nt=st_gap,
                    close_site_mode=cs_mode,
                    compute_cov=(cov_loc is not None),
                )
                coop_fac = (
                    COOP_CATALYTIC_BURST_PROXIMATE
                    if cs_mode == "proximate_cooperative"
                    else COOP_CATALYTIC_BURST_BOLTZMANN
                )
                for a_i, (ki_a, _ka_a, kap_a) in enumerate(entries_c):
                    tha = ths[a_i]
                    r_sum += kap_a * tha
                    bnd_loc[ki_a] = bnd_loc.get(ki_a, 0.0) + tha
                    if cov_loc is not None and cov_m is not None:
                        for b_i, (ki_b, _ka_b, _kap_b) in enumerate(entries_c):
                            cab = cov_m[a_i][b_i]
                            cov_loc[(ki_a, ki_b)] = cov_loc.get((ki_a, ki_b), 0.0) + cab
                            if dr_loc is not None:
                                dr_loc[ki_b] = dr_loc.get(ki_b, 0.0) + kap_a * cab
                for (loc_a, loc_b), p_adj_ab in adj_pairs.items():
                    if p_adj_ab > 0.0:
                        r_sum += coop_fac * (entries_c[loc_a][2] + entries_c[loc_b][2]) * p_adj_ab
            elif is_clique:
                zs = [ka_e * f_v[ki_e] for ki_e, ka_e, _kap_e in entries_c]
                z_tot = math.fsum(zs)
                inv_d = 1.0 / (1.0 + z_tot)
                ths = [zv * inv_d for zv in zs]
                for a_i, (ki_a, _ka_a, kap_a) in enumerate(entries_c):
                    tha = ths[a_i]
                    r_sum += kap_a * tha
                    bnd_loc[ki_a] = bnd_loc.get(ki_a, 0.0) + tha
                    if cov_loc is not None:
                        for b_i, (ki_b, _ka_b, _kap_b) in enumerate(entries_c):
                            cab = (tha * (1.0 - tha)) if a_i == b_i else (-tha * ths[b_i])
                            cov_loc[(ki_a, ki_b)] = cov_loc.get((ki_a, ki_b), 0.0) + cab
                            if dr_loc is not None:
                                dr_loc[ki_b] = dr_loc.get(ki_b, 0.0) + kap_a * cab
            else:
                zs = [ka_e * f_v[ki_e] for ki_e, ka_e, _kap_e in entries_c]
                if cov_loc is not None:
                    _lnz, ths, cov_m = _ec._eval_interval_dp_lnz_occupancies_and_cov(p_idx, zs)
                    for a_i, (ki_a, _ka_a, kap_a) in enumerate(entries_c):
                        tha = ths[a_i]
                        r_sum += kap_a * tha
                        bnd_loc[ki_a] = bnd_loc.get(ki_a, 0.0) + tha
                        for b_i, (ki_b, _ka_b, _kap_b) in enumerate(entries_c):
                            cab = cov_m[a_i][b_i]
                            cov_loc[(ki_a, ki_b)] = cov_loc.get((ki_a, ki_b), 0.0) + cab
                            if dr_loc is not None:
                                dr_loc[ki_b] = dr_loc.get(ki_b, 0.0) + kap_a * cab
                else:
                    _lnz, ths = _ec._eval_interval_dp_lnz_and_occupancies(p_idx, zs)
                    for a_i, (ki_a, _ka_a, kap_a) in enumerate(entries_c):
                        tha = ths[a_i]
                        r_sum += kap_a * tha
                        bnd_loc[ki_a] = bnd_loc.get(ki_a, 0.0) + tha

        s_val = max(floor_s, min(1.0, 1.0 / (1.0 + max(0.0, r_sum))))
        mult_eff = (weight_c * s_val) if scale_by_survival else weight_c
        if mult_eff > 0.0:
            for ik, th_ik in bnd_loc.items():
                if th_ik != 0.0:
                    g_acc[ik] += mult_eff * th_ik
            if j_acc is not None and cov_loc is not None:
                at_floor = (1.0 + r_sum) >= inv_floor_s
                for (ik, jk), cij in cov_loc.items():
                    if cij != 0.0:
                        j_acc[ik][jk] += mult_eff * cij
                if scale_by_survival and not at_floor and dr_loc is not None:
                    for ik, th_ik in bnd_loc.items():
                        if th_ik == 0.0:
                            continue
                        row_j = j_acc[ik]
                        fac_ik = -mult_eff * th_ik * s_val
                        for jk, dr_j in dr_loc.items():
                            if dr_j != 0.0:
                                row_j[jk] += fac_ik * dr_j
        if need_unit_psi:
            unit_psi = [0.0] * n_k
            for ik, th_ik in bnd_loc.items():
                unit_psi[ik] = (s_val * th_ik) if scale_by_survival else th_ik
            return s_val, unit_psi
        return s_val, []

    def _build_2site_profile_at_x(xv: float, tag_pfx: str) -> list[dict[str, Any]] | None:
        phys_c = res_iso.get("physCoords") or {}
        all_pks_c = list(always_pks_set) + [pk0, pk1]
        if not all_pks_c or any(int(pk_c[2]) <= 0 for pk_c in all_pks_c):
            return None
        pv = _p_vec_k(xv)
        out_p: list[dict[str, Any]] = []
        for m_i, pm_v in enumerate(pv):
            if pm_v <= 1e-11:
                continue
            ivs_p: list[tuple[int, int]] = []
            for pk_f in sorted(always_pks_set):
                _txf, usf, uef = phys_c.get(pk_f, pk_f)
                ivs_p.append((int(usf), int(uef)))
            if m_i & 1:
                _tx0, us0, ue0 = phys_c.get(pk0, pk0)
                ivs_p.append((int(us0), int(ue0)))
            if m_i & 2:
                _tx1, us1, ue1 = phys_c.get(pk1, pk1)
                ivs_p.append((int(us1), int(ue1)))
            ivs_s = sorted(set(ivs_p))
            out_p.append(
                {
                    "transcriptId": f"{tag_pfx}_{m_i}",
                    "isoformType": "ale",
                    "expressionShare": pm_v,
                    "utrLengthNt": max((iv[1] for iv in ivs_s), default=0),
                    "siteCoordinates": [f"{a}-{b}" for a, b in ivs_s],
                }
            )
        return out_p

    def _solve_kinetic_state_point(ctx: dict[str, Any], c4_vec: tuple[float, float, float, float]) -> tuple[list[float], list[float], list[list[float]], list[list[float]], bool]:
        """Solve `G(u, c4_vec) = 0` to `<= 1e-12`, returning `(s4_vec, u_sol, j_sol, unit_psi_m4, converged)`."""
        if ctx.get("empty"):
            return [1.0, 1.0, 1.0, 1.0], [], [], [[], [], [], []], True
        f_tots: list[float] = ctx["f_tots"]
        u_maxs: list[float] = ctx["u_maxs"]
        bg_cap_s: float = ctx["bg_cap_s"]
        bg_has_pool: list[bool] = ctx["bg_has_pool"]
        cds_mol_s: list[float] = ctx["cds_mol_s"]
        cds_ka_s: list[float] = ctx["cds_ka_s"]
        n_k = len(f_tots)
        scale_m = not bool(ctx["is_base_a"])

        def _eval_gj(u_in: list[float], need_j: bool) -> tuple[list[float], list[list[float]], list[float], list[list[float]]]:
            f_v = [math.exp(max(-700.0, min(50.0, uc))) for uc in u_in]
            g_v = [0.0] * n_k
            j_m: list[list[float]] | None = [[0.0] * n_k for _ in range(n_k)] if need_j else None
            for ik in range(n_k):
                fc = f_v[ik]
                bg_b = 0.0
                bg_d = 0.0
                if bg_has_pool[ik]:
                    kf_b = 1.5 * fc
                    dn_b = 1.0 + kf_b
                    th_b = kf_b / dn_b
                    bg_b = bg_cap_s * th_b
                    bg_d = bg_cap_s * (th_b / dn_b)
                if cds_mol_s[ik] > 0.0 and cds_ka_s[ik] > 0.0:
                    kf_c = cds_ka_s[ik] * fc
                    dn_c = 1.0 + kf_c
                    th_c = kf_c / dn_c
                    bg_b += cds_mol_s[ik] * th_c
                    bg_d += cds_mol_s[ik] * (th_c / dn_c)
                g_v[ik] = fc + bg_b - f_tots[ik]
                if j_m is not None:
                    j_m[ik][ik] = fc + bg_d
            for mc_bg, comps_bg, sc_bg in ctx["bg_subpops"]:
                _eval_subpop_point_and_jac(comps_bg, f_v, mc_bg, sc_bg, g_v, j_m)
            s4_out = [1.0] * 4
            psi4_out: list[list[float]] = []
            for m_mask in range(4):
                sm, psim = _eval_subpop_point_and_jac(
                    ctx["mask_comps_4"][m_mask], f_v, c4_vec[m_mask], scale_m, g_v, j_m, need_unit_psi=True
                )
                s4_out[m_mask] = sm
                psi4_out.append(psim)
            return g_v, (j_m if j_m is not None else []), s4_out, psi4_out

        u_cur = list(ctx["u_warm"])
        s4_fin = [1.0] * 4
        j_fin: list[list[float]] = []
        psi4_fin: list[list[float]] = [[0.0] * n_k for _ in range(4)]
        if n_k > 0:
            for _it in range(max(0, int(max_inner_newton_iters))):
                g_c, j_c, s4_c, psi4_c = _eval_gj(u_cur, need_j=True)
                s4_fin, j_fin, psi4_fin = s4_c, j_c, psi4_c
                gnorm = max((abs(v) for v in g_c), default=0.0)
                if gnorm <= 1e-13:
                    break
                du = _solve_general_linear_system(j_c, [-v for v in g_c])
                if du is None:
                    break
                mdu = max((abs(v) for v in du), default=0.0)
                alp = min(1.0, 8.0 / mdu) if mdu > 8.0 else 1.0
                accepted = False
                for _ls in range(18):
                    ut = [min(u_maxs[i], max(-700.0, u_cur[i] + alp * du[i])) for i in range(n_k)]
                    g_t, _, s4_t, psi4_t = _eval_gj(ut, need_j=False)
                    tnorm = max((abs(v) for v in g_t), default=0.0)
                    if tnorm < gnorm or tnorm <= 1e-13:
                        u_cur = ut
                        s4_fin = s4_t
                        psi4_fin = psi4_t
                        accepted = True
                        break
                    alp *= 0.5
                if not accepted:
                    break
            g_c, j_fin, s4_fin, psi4_fin = _eval_gj(u_cur, need_j=True)
            fin_gnorm = max((abs(v) for v in g_c), default=0.0)
            s_valid = all(math.isfinite(sv) and 0.0 < sv <= 1.0 + 1e-12 for sv in s4_fin)
            if fin_gnorm <= 1e-12:
                ctx["u_warm"] = list(u_cur)
        else:
            _, _, s4_fin, psi4_fin = _eval_gj([], need_j=False)
            fin_gnorm = 0.0
            s_valid = all(math.isfinite(sv) and 0.0 < sv <= 1.0 + 1e-12 for sv in s4_fin)
        return s4_fin, u_cur, j_fin, psi4_fin, (fin_gnorm <= 1e-12 and s_valid)

    best_min_val = math.inf
    best_max_val = -math.inf
    best_min_x = 0.5 * (x_min + x_max)
    best_max_x = 0.5 * (x_min + x_max)
    all_inner_pts_converged = True

    def _record_converged_pt(xv: float, lfc_v: float, ok_pt: bool) -> None:
        nonlocal best_min_val, best_max_val, best_min_x, best_max_x, all_inner_pts_converged
        if not ok_pt or not math.isfinite(lfc_v):
            all_inner_pts_converged = False
            return
        if lfc_v < best_min_val:
            best_min_val = lfc_v
            best_min_x = xv
        if lfc_v > best_max_val:
            best_max_val = lfc_v
            best_max_x = xv

    def _eval_exact_kinetic_lfc(xv: float) -> tuple[float, bool]:
        p4 = _p_vec_k(xv)
        m_gt_a = float(ctx_ka["m_gt"])
        m_gt_b = float(ctx_kb["m_gt"])
        c4_a = (m_gt_a * p4[0], m_gt_a * p4[1], m_gt_a * p4[2], m_gt_a * p4[3])
        s4_a, _, _, _, ok_a = _solve_kinetic_state_point(ctx_ka, c4_a)
        if cal_mode == "baseline_calibrated":
            c4_b = (
                m_gt_b * p4[0] / s4_a[0],
                m_gt_b * p4[1] / s4_a[1],
                m_gt_b * p4[2] / s4_a[2],
                m_gt_b * p4[3] / s4_a[3],
            )
            s4_b, _, _, _, ok_b = _solve_kinetic_state_point(ctx_kb, c4_b)
            ratio_ba = math.fsum(p4[m] * (s4_b[m] / s4_a[m]) for m in range(4))
            val_out = math.log2(max(1e-12, ratio_ba)) + tf_lfc_offset
            ok_both = bool(ok_a and ok_b)
            _record_converged_pt(xv, val_out, ok_both)
            return val_out, ok_both
        c4_b_u = (m_gt_b * p4[0], m_gt_b * p4[1], m_gt_b * p4[2], m_gt_b * p4[3])
        s4_b_u, _, _, _, ok_bu = _solve_kinetic_state_point(ctx_kb, c4_b_u)
        sa_tot = max(1e-12, math.fsum(p4[m] * s4_a[m] for m in range(4)))
        sb_tot = max(1e-12, math.fsum(p4[m] * s4_b_u[m] for m in range(4)))
        val_out = math.log2(sb_tot / sa_tot) + tf_lfc_offset
        ok_both = bool(ok_a and ok_bu)
        _record_converged_pt(xv, val_out, ok_both)
        return val_out, ok_both

    # Krawczyk interval contraction is supported when `cs_mode == "none"`, `max_nk <= 48`, and `max_bg_subpops <= 400`
    max_nk = max(len(ctx_ka.get("k_rids") or ()), len(ctx_kb.get("k_rids") or ()))
    max_bg_subpops = max(len(ctx_ka.get("bg_subpops") or ()), len(ctx_kb.get("bg_subpops") or ()))
    if max_bg_subpops > 400:
        # Delegate giant-transcriptome (>400 background subpopulations) sampling to the vectorized Anderson solver
        mid_v_f = float(res_iso["minLog2FC"])
        return {
            "certifiedGlobalBounds": False,
            "boundGuarantee": "sampled_shared_configurations_range_only",
            "minLog2FC": mid_v_f,
            "maxLog2FC": float(res_iso["maxLog2FC"]),
            "innerMinLog2FC": mid_v_f,
            "innerMaxLog2FC": mid_v_f,
            "delegatedLargeTranscriptome": True,
            "evaluatedSubintervals": 0,
        }
    can_certify_krawczyk = (cs_mode == "none" and max_nk <= 48)
    n_grid_init = 12 if can_certify_krawczyk else 4
    pts = [x_min + (x_max - x_min) * (k / float(n_grid_init)) for k in range(n_grid_init + 1)]
    pt_evals = [_eval_exact_kinetic_lfc(xv) for xv in pts]
    pt_lfcs = [ev[0] for ev in pt_evals]
    pt_oks = [ev[1] for ev in pt_evals]
    fallback_mid = float(res_iso.get("nestedSharedLog2FC", res_iso["minLog2FC"]))
    inner_min = best_min_val if math.isfinite(best_min_val) else fallback_mid
    inner_max = best_max_val if math.isfinite(best_max_val) else fallback_mid
    if not all_inner_pts_converged:
        can_certify_krawczyk = False

    if can_certify_krawczyk:
        # Golden-section interior polish around grid minimizer and maximizer
        phi_gs = 0.5 * (math.sqrt(5.0) - 1.0)
        idx_min_g = min(range(len(pts)), key=lambda i: pt_lfcs[i])
        idx_max_g = max(range(len(pts)), key=lambda i: pt_lfcs[i])
        for idx_ext, find_max in ((idx_min_g, False), (idx_max_g, True)):
            a_g = pts[max(0, idx_ext - 1)]
            b_g = pts[min(len(pts) - 1, idx_ext + 1)]
            if b_g - a_g <= 1e-10:
                continue
            x1_g = b_g - phi_gs * (b_g - a_g)
            x2_g = a_g + phi_gs * (b_g - a_g)
            f1_g, _ = _eval_exact_kinetic_lfc(x1_g)
            f2_g, _ = _eval_exact_kinetic_lfc(x2_g)
            inner_min = best_min_val if math.isfinite(best_min_val) else inner_min
            inner_max = best_max_val if math.isfinite(best_max_val) else inner_max
            for _gs_it in range(8):
                if (f1_g > f2_g) if find_max else (f1_g < f2_g):
                    b_g = x2_g
                    x2_g = x1_g
                    f2_g = f1_g
                    x1_g = b_g - phi_gs * (b_g - a_g)
                    f1_g, _ = _eval_exact_kinetic_lfc(x1_g)
                else:
                    a_g = x1_g
                    x1_g = x2_g
                    f1_g = f2_g
                    x2_g = a_g + phi_gs * (b_g - a_g)
                    f2_g, _ = _eval_exact_kinetic_lfc(x2_g)
                inner_min = best_min_val if math.isfinite(best_min_val) else inner_min
                inner_max = best_max_val if math.isfinite(best_max_val) else inner_max
        if not all_inner_pts_converged:
            return {
                "certifiedGlobalBounds": False,
                "boundGuarantee": "sampled_shared_configurations_range_only",
                "minLog2FC": inner_min,
                "maxLog2FC": inner_max,
                "innerMinLog2FC": inner_min,
                "innerMaxLog2FC": inner_max,
                "minIsoformProfiles": _build_2site_profile_at_x(best_min_x, "kin_min") if math.isfinite(best_min_val) else None,
                "maxIsoformProfiles": _build_2site_profile_at_x(best_max_x, "kin_max") if math.isfinite(best_max_val) else None,
                "allInnerPointsConverged": False,
                "evaluatedSubintervals": n_grid_init,
            }
    else:
        return {
            "certifiedGlobalBounds": False,
            "boundGuarantee": "sampled_shared_configurations_range_only",
            "minLog2FC": inner_min,
            "maxLog2FC": inner_max,
            "innerMinLog2FC": inner_min,
            "innerMaxLog2FC": inner_max,
            "minIsoformProfiles": _build_2site_profile_at_x(best_min_x, "kin_min") if math.isfinite(best_min_val) else None,
            "maxIsoformProfiles": _build_2site_profile_at_x(best_max_x, "kin_max") if math.isfinite(best_max_val) else None,
            "allInnerPointsConverged": bool(all_inner_pts_converged),
            "evaluatedSubintervals": n_grid_init,
        }

    def _enclose_subpop_jac_box(
        sub_comps: list[tuple[list[tuple[int, float, float]], list[int], bool]],
        f_lo: list[float],
        f_hi: list[float],
        c_lo: float,
        c_hi: float,
        scale_by_survival: bool,
        j_lo: list[list[float]],
        j_hi: list[list[float]],
    ) -> tuple[float, float]:
        """Accumulate rigorous sparse Clarke/Jacobian interval enclosure of `c * (S if scale else 1) * theta` over `[f_lo, f_hi]`."""
        if not sub_comps:
            return 1.0, 1.0
        r_lo = 0.0
        r_hi = 0.0
        th_k_lo: dict[int, float] = {}
        th_k_hi: dict[int, float] = {}
        cov_lo: dict[tuple[int, int], float] = {}
        cov_hi: dict[tuple[int, int], float] = {}
        dr_lo: dict[int, float] = {}
        dr_hi: dict[int, float] = {}

        for entries_c, p_idx, is_clique, _spans_c in sub_comps:
            m_c = len(entries_c)
            zlo = [ka_e * f_lo[ki_e] for ki_e, ka_e, _kap_e in entries_c]
            zhi = [ka_e * f_hi[ki_e] for ki_e, ka_e, _kap_e in entries_c]
            kaps = [kap_e for _ki_e, _ka_e, kap_e in entries_c]
            tlo_c = [0.0] * m_c
            thi_c = [0.0] * m_c
            if m_c == 1:
                tlo_c[0] = zlo[0] / (1.0 + zlo[0])
                thi_c[0] = zhi[0] / (1.0 + zhi[0])
                r_lo += kaps[0] * tlo_c[0]
                r_hi += kaps[0] * thi_c[0]
            elif is_clique:
                sz_lo = math.fsum(zlo)
                sz_hi = math.fsum(zhi)
                for a_i in range(m_c):
                    tlo_c[a_i] = zlo[a_i] / (1.0 + zlo[a_i] + (sz_hi - zhi[a_i]))
                    thi_c[a_i] = zhi[a_i] / (1.0 + zhi[a_i] + (sz_lo - zlo[a_i]))
                rc_lo, rc_hi = _eval_fractional_clique_box_bounds(kaps, zlo, zhi)
                r_lo += rc_lo
                r_hi += rc_hi
            else:
                lnz_lo, _ = _ec._eval_interval_dp_lnz_and_occupancies(p_idx, zlo)
                lnz_hi, _ = _ec._eval_interval_dp_lnz_and_occupancies(p_idx, zhi)
                for a_i in range(m_c):
                    ba_lo = _ec._interval_dp_marginal_ratio_ba(p_idx, zlo, a_i)
                    ba_hi = _ec._interval_dp_marginal_ratio_ba(p_idx, zhi, a_i)
                    tl = zlo[a_i] * ba_lo * math.exp(min(0.0, lnz_lo - lnz_hi)) if zlo[a_i] > 0.0 else 0.0
                    th = min(1.0, zhi[a_i] * ba_hi * math.exp(min(50.0, lnz_hi - lnz_lo))) if zhi[a_i] > 0.0 else 0.0
                    tlo_c[a_i] = max(0.0, min(1.0, tl))
                    thi_c[a_i] = max(tlo_c[a_i], min(1.0, th))
                    r_lo += kaps[a_i] * tlo_c[a_i]
                    r_hi += kaps[a_i] * thi_c[a_i]

            if c_hi > 0.0:
                for a_i, (ki_a, _ka_a, kap_a) in enumerate(entries_c):
                    tl_a, th_a = tlo_c[a_i], thi_c[a_i]
                    th_k_lo[ki_a] = th_k_lo.get(ki_a, 0.0) + tl_a
                    th_k_hi[ki_a] = th_k_hi.get(ki_a, 0.0) + th_a
                    v_end_lo = min(tl_a * (1.0 - tl_a), th_a * (1.0 - th_a))
                    v_end_hi = 0.25 if (tl_a <= 0.5 <= th_a) else max(tl_a * (1.0 - tl_a), th_a * (1.0 - th_a))
                    cov_lo[(ki_a, ki_a)] = cov_lo.get((ki_a, ki_a), 0.0) + v_end_lo
                    cov_hi[(ki_a, ki_a)] = cov_hi.get((ki_a, ki_a), 0.0) + v_end_hi
                    dr_lo[ki_a] = dr_lo.get(ki_a, 0.0) + kap_a * v_end_lo
                    dr_hi[ki_a] = dr_hi.get(ki_a, 0.0) + kap_a * v_end_hi
                    for b_i in range(m_c):
                        if b_i == a_i:
                            continue
                        ki_b = entries_c[b_i][0]
                        tl_b, th_b = tlo_c[b_i], thi_c[b_i]
                        if is_clique:
                            cab_lo = -th_a * th_b
                            cab_hi = -tl_a * tl_b
                        else:
                            cab_lo = -min(th_a * th_b, (1.0 - tl_a) * (1.0 - tl_b))
                            cab_hi = min(th_a * (1.0 - tl_b), th_b * (1.0 - tl_a))
                        cov_lo[(ki_a, ki_b)] = cov_lo.get((ki_a, ki_b), 0.0) + cab_lo
                        cov_hi[(ki_a, ki_b)] = cov_hi.get((ki_a, ki_b), 0.0) + cab_hi
                        dr_lo[ki_b] = dr_lo.get(ki_b, 0.0) + kap_a * cab_lo
                        dr_hi[ki_b] = dr_hi.get(ki_b, 0.0) + kap_a * cab_hi

        s_lo = max(floor_s, min(1.0, 1.0 / (1.0 + max(0.0, r_hi))))
        s_hi = max(s_lo, min(1.0, 1.0 / (1.0 + max(0.0, r_lo))))
        if c_hi <= 0.0:
            return s_lo, s_hi

        if not scale_by_survival:
            for (ik, jk), cl_v in cov_lo.items():
                ch_v = cov_hi[(ik, jk)]
                if cl_v == 0.0 and ch_v == 0.0:
                    continue
                ml, mh = _interval_mul_pair(c_lo, c_hi, cl_v, ch_v)
                j_lo[ik][jk] += ml
                j_hi[ik][jk] += mh
            return s_lo, s_hi

        all_at_floor = (1.0 + r_lo) >= inv_floor_s
        straddles_floor = (1.0 + r_lo) < inv_floor_s < (1.0 + r_hi)
        s2_lo = s_lo * s_lo
        s2_hi = s_hi * s_hi
        active_ks = sorted(set(th_k_lo.keys()) | set(dr_lo.keys()))
        for jk in active_ks:
            if all_at_floor:
                ds_lo_j = ds_hi_j = 0.0
            else:
                p_lo, p_hi = _interval_mul_pair(s2_lo, s2_hi, dr_lo.get(jk, 0.0), dr_hi.get(jk, 0.0))
                ds_lo_j, ds_hi_j = -p_hi, -p_lo
                if straddles_floor:
                    ds_lo_j = min(ds_lo_j, 0.0)
                    ds_hi_j = max(ds_hi_j, 0.0)
            for ik in active_ks:
                t1_lo, t1_hi = _interval_mul_pair(s_lo, s_hi, cov_lo.get((ik, jk), 0.0), cov_hi.get((ik, jk), 0.0))
                t2_lo, t2_hi = _interval_mul_pair(th_k_lo.get(ik, 0.0), th_k_hi.get(ik, 0.0), ds_lo_j, ds_hi_j)
                d_lo = t1_lo + t2_lo
                d_hi = t1_hi + t2_hi
                if d_lo == 0.0 and d_hi == 0.0:
                    continue
                ml, mh = _interval_mul_pair(c_lo, c_hi, d_lo, d_hi)
                j_lo[ik][jk] += ml
                j_hi[ik][jk] += mh
        return s_lo, s_hi

    def _krawczyk_enclose_state(
        ctx: dict[str, Any],
        c4_lo: tuple[float, float, float, float],
        c4_hi: tuple[float, float, float, float],
    ) -> tuple[bool, list[float], list[float]]:
        """Certify `u^*(x)` enclosure on `[c4_lo, c4_hi]` via Krawczyk contraction, returning `(ok, s4_lo, s4_hi)`."""
        if ctx.get("empty"):
            return True, [1.0] * 4, [1.0] * 4
        c4_mid = (
            0.5 * (c4_lo[0] + c4_hi[0]),
            0.5 * (c4_lo[1] + c4_hi[1]),
            0.5 * (c4_lo[2] + c4_hi[2]),
            0.5 * (c4_lo[3] + c4_hi[3]),
        )
        s4_c, u_c, j_c, psi4_c, ok_c = _solve_kinetic_state_point(ctx, c4_mid)
        if not ok_c:
            return False, s4_c, s4_c
        f_tots: list[float] = ctx["f_tots"]
        n_k = len(f_tots)
        if n_k == 0:
            return True, s4_c, s4_c

        # Point residual `G(u_c, c4_mid)` + parameter variation `(c4 - c4_mid) * psi4_c`
        f_c = [math.exp(max(-700.0, min(50.0, uc))) for uc in u_c]
        g_pt = [0.0] * n_k
        bg_cap_s: float = ctx["bg_cap_s"]
        bg_has_pool: list[bool] = ctx["bg_has_pool"]
        scale_m = not bool(ctx["is_base_a"])
        for ik in range(n_k):
            fc = f_c[ik]
            bg_b = (bg_cap_s * (1.5 * fc) / (1.0 + 1.5 * fc)) if bg_has_pool[ik] else 0.0
            g_pt[ik] = fc + bg_b - f_tots[ik]
        for mc_bg, comps_bg, sc_bg in ctx["bg_subpops"]:
            _eval_subpop_point_and_jac(comps_bg, f_c, mc_bg, sc_bg, g_pt, None)
        for m_mask in range(4):
            for ik in range(n_k):
                g_pt[ik] += c4_mid[m_mask] * psi4_c[m_mask][ik]

        r_inv = _invert_small_dense_matrix(j_c)
        if r_inv is None:
            return False, s4_c, s4_c

        g_box_lo = list(g_pt)
        g_box_hi = list(g_pt)
        for m_mask in range(4):
            dc_lo = c4_lo[m_mask] - c4_mid[m_mask]
            dc_hi = c4_hi[m_mask] - c4_mid[m_mask]
            for ik in range(n_k):
                pv = psi4_c[m_mask][ik]
                if pv >= 0.0:
                    g_box_lo[ik] += dc_lo * pv
                    g_box_hi[ik] += dc_hi * pv
                else:
                    g_box_lo[ik] += dc_hi * pv
                    g_box_hi[ik] += dc_lo * pv

        # `y = -R * G(u_c, C)`
        y_abs = [0.0] * n_k
        for i in range(n_k):
            ylo = 0.0
            yhi = 0.0
            row_r = r_inv[i]
            for j in range(n_k):
                neg_rij = -row_r[j]
                if neg_rij >= 0.0:
                    ylo += neg_rij * g_box_lo[j]
                    yhi += neg_rij * g_box_hi[j]
                else:
                    ylo += neg_rij * g_box_hi[j]
                    yhi += neg_rij * g_box_lo[j]
            y_abs[i] = max(abs(ylo), abs(yhi)) * (1.0 + 1e-12) + 1e-15

        rad = [max(1e-12, 2.5 * y_abs[i]) for i in range(n_k)]
        if max(rad) > 1.2:
            return False, s4_c, s4_c

        contracted_rad: list[float] | None = None
        for _try_k in range(2):
            f_lo = [math.exp(max(-700.0, u_c[i] - rad[i])) for i in range(n_k)]
            f_hi = [min(f_tots[i], math.exp(min(50.0, u_c[i] + rad[i]))) for i in range(n_k)]
            j_lo = [[0.0] * n_k for _ in range(n_k)]
            j_hi = [[0.0] * n_k for _ in range(n_k)]
            for ik in range(n_k):
                bg_d_lo = 0.0
                bg_d_hi = 0.0
                if bg_has_pool[ik]:
                    # `f / (1 + 1.5 f)^2` on `[f_lo, f_hi]`
                    d1 = (1.5 * f_lo[ik]) / ((1.0 + 1.5 * f_lo[ik]) ** 2)
                    d2 = (1.5 * f_hi[ik]) / ((1.0 + 1.5 * f_hi[ik]) ** 2)
                    d_pk = 0.25 if (f_lo[ik] <= (1.0 / 1.5) <= f_hi[ik]) else max(d1, d2)
                    bg_d_lo = bg_cap_s * min(d1, d2)
                    bg_d_hi = bg_cap_s * d_pk
                j_lo[ik][ik] = f_lo[ik] + bg_d_lo
                j_hi[ik][ik] = f_hi[ik] + bg_d_hi
            for mc_bg, comps_bg, sc_bg in ctx["bg_subpops"]:
                _enclose_subpop_jac_box(comps_bg, f_lo, f_hi, mc_bg, mc_bg, sc_bg, j_lo, j_hi)
            for m_mask in range(4):
                _enclose_subpop_jac_box(
                    ctx["mask_comps_4"][m_mask], f_lo, f_hi, c4_lo[m_mask], c4_hi[m_mask], scale_m, j_lo, j_hi
                )

            # `M = I - R * J(U, C)`
            k_rad = [0.0] * n_k
            for i in range(n_k):
                row_r = r_inv[i]
                acc_r = y_abs[i]
                for k_col in range(n_k):
                    ml_ik = 1.0 if i == k_col else 0.0
                    mh_ik = ml_ik
                    for j in range(n_k):
                        neg_rij = -row_r[j]
                        if neg_rij >= 0.0:
                            ml_ik += neg_rij * j_lo[j][k_col]
                            mh_ik += neg_rij * j_hi[j][k_col]
                        else:
                            ml_ik += neg_rij * j_hi[j][k_col]
                            mh_ik += neg_rij * j_lo[j][k_col]
                    acc_r += max(abs(ml_ik), abs(mh_ik)) * rad[k_col] * (1.0 + 1e-12)
                k_rad[i] = acc_r

            if all(k_rad[i] < 0.98 * rad[i] for i in range(n_k)):
                contracted_rad = k_rad
                break
            rad = [max(rad[i], 2.2 * k_rad[i]) for i in range(n_k)]
            if max(rad) > 1.2:
                break

        if contracted_rad is None:
            return False, s4_c, s4_c

        f_fin_lo = [math.exp(max(-700.0, u_c[i] - contracted_rad[i])) for i in range(n_k)]
        f_fin_hi = [min(f_tots[i], math.exp(min(50.0, u_c[i] + contracted_rad[i]))) for i in range(n_k)]
        s4_lo_out = [1.0] * 4
        s4_hi_out = [1.0] * 4
        for m_mask in range(4):
            ibox_m = [
                (tx_m, us_m, ue_m, re_s, ka_s * f_fin_lo[ki], ka_s * f_fin_hi[ki], ugid)
                for (tx_m, us_m, ue_m, re_s, ka_s, ugid, ki) in ctx["mask_ibox_specs_4"][m_mask]
                if f_fin_hi[ki] > 0.0 and ka_s > 0.0
            ]
            sm_lo, sm_hi = _eval_subpop_survival_interval_from_activity_box(
                ibox_m,
                overlap_mode=ov_mode,
                steric_gap_nt=st_gap,
                survival_formula="coupled_steady_state_kinetic",
                close_site_mode=cs_mode,
            )
            s4_lo_out[m_mask] = sm_lo
            s4_hi_out[m_mask] = sm_hi
        return True, s4_lo_out, s4_hi_out

    def _enclose_kinetic_lfc_subinterval(xl: float, xr: float) -> tuple[bool, float, float]:
        p_l = _p_vec_k(xl)
        p_r = _p_vec_k(xr)
        m_gt_a = float(ctx_ka["m_gt"])
        m_gt_b = float(ctx_kb["m_gt"])
        p4_lo = (min(p_l[0], p_r[0]), min(p_l[1], p_r[1]), min(p_l[2], p_r[2]), min(p_l[3], p_r[3]))
        p4_hi = (max(p_l[0], p_r[0]), max(p_l[1], p_r[1]), max(p_l[2], p_r[2]), max(p_l[3], p_r[3]))
        c4_a_lo = (m_gt_a * p4_lo[0], m_gt_a * p4_lo[1], m_gt_a * p4_lo[2], m_gt_a * p4_lo[3])
        c4_a_hi = (m_gt_a * p4_hi[0], m_gt_a * p4_hi[1], m_gt_a * p4_hi[2], m_gt_a * p4_hi[3])
        ok_a, sa4_lo, sa4_hi = _krawczyk_enclose_state(ctx_ka, c4_a_lo, c4_a_hi)
        if not ok_a:
            return False, -math.inf, math.inf
        if cal_mode == "baseline_calibrated":
            c4_b_lo = (
                m_gt_b * p4_lo[0] / sa4_hi[0],
                m_gt_b * p4_lo[1] / sa4_hi[1],
                m_gt_b * p4_lo[2] / sa4_hi[2],
                m_gt_b * p4_lo[3] / sa4_hi[3],
            )
            c4_b_hi = (
                m_gt_b * p4_hi[0] / sa4_lo[0],
                m_gt_b * p4_hi[1] / sa4_lo[1],
                m_gt_b * p4_hi[2] / sa4_lo[2],
                m_gt_b * p4_hi[3] / sa4_lo[3],
            )
            ok_b, sb4_lo, sb4_hi = _krawczyk_enclose_state(ctx_kb, c4_b_lo, c4_b_hi)
            if not ok_b:
                return False, -math.inf, math.inf
            q_lo = [sb4_lo[m] / sa4_hi[m] for m in range(4)]
            q_hi = [sb4_hi[m] / sa4_lo[m] for m in range(4)]
            r_lo = max(1e-12, min(math.fsum(p_l[m] * q_lo[m] for m in range(4)), math.fsum(p_r[m] * q_lo[m] for m in range(4))))
            r_hi = max(r_lo, max(math.fsum(p_l[m] * q_hi[m] for m in range(4)), math.fsum(p_r[m] * q_hi[m] for m in range(4))))
            return True, math.log2(r_lo) + tf_lfc_offset, math.log2(r_hi) + tf_lfc_offset

        c4_bu_lo = (m_gt_b * p4_lo[0], m_gt_b * p4_lo[1], m_gt_b * p4_lo[2], m_gt_b * p4_lo[3])
        c4_bu_hi = (m_gt_b * p4_hi[0], m_gt_b * p4_hi[1], m_gt_b * p4_hi[2], m_gt_b * p4_hi[3])
        ok_bu, sb4_lo, sb4_hi = _krawczyk_enclose_state(ctx_kb, c4_bu_lo, c4_bu_hi)
        if not ok_bu:
            return False, -math.inf, math.inf
        sa_tot_lo = max(1e-12, min(math.fsum(p_l[m] * sa4_lo[m] for m in range(4)), math.fsum(p_r[m] * sa4_lo[m] for m in range(4))))
        sa_tot_hi = max(sa_tot_lo, max(math.fsum(p_l[m] * sa4_hi[m] for m in range(4)), math.fsum(p_r[m] * sa4_hi[m] for m in range(4))))
        sb_tot_lo = max(1e-12, min(math.fsum(p_l[m] * sb4_lo[m] for m in range(4)), math.fsum(p_r[m] * sb4_lo[m] for m in range(4))))
        sb_tot_hi = max(sb_tot_lo, max(math.fsum(p_l[m] * sb4_hi[m] for m in range(4)), math.fsum(p_r[m] * sb4_hi[m] for m in range(4))))
        return True, math.log2(sb_tot_lo / sa_tot_hi) + tf_lfc_offset, math.log2(sb_tot_hi / sa_tot_lo) + tf_lfc_offset

    thr_15 = math.log2(1.5)
    sub_list_k: list[list[Any]] = []
    for k_i in range(n_grid_init):
        xl_k, xr_k = pts[k_i], pts[k_i + 1]
        ok_k, lo_k, hi_k = _enclose_kinetic_lfc_subinterval(xl_k, xr_k)
        if ok_k:
            lo_k = min(lo_k, pt_lfcs[k_i], pt_lfcs[k_i + 1])
            hi_k = max(hi_k, pt_lfcs[k_i], pt_lfcs[k_i + 1])
            sub_list_k.append([xl_k, xr_k, True, lo_k, hi_k, pt_lfcs[k_i], pt_lfcs[k_i + 1]])
        else:
            sub_list_k.append([xl_k, xr_k, False, -math.inf, math.inf, pt_lfcs[k_i], pt_lfcs[k_i + 1]])

    for _split_k in range(36):
        best_i = -1
        best_p = -1.0
        cur_omin = min(s[3] for s in sub_list_k)
        cur_omax = max(s[4] for s in sub_list_k)
        for idx_s, (xls, xrs, oks, los, his, _vl, _vr) in enumerate(sub_list_k):
            if xrs - xls <= 1e-8:
                continue
            if not oks:
                pr = 1e6 + (xrs - xls)
            else:
                ws = his - los
                if ws <= 2e-5:
                    continue
                strad_0 = (los <= 1e-6 and his >= -1e-6) and not (inner_min < -1e-6 and inner_max > 1e-6)
                strad_15 = (abs(los) < thr_15 <= abs(his)) or (abs(his) < thr_15 <= abs(los))
                touch_e = (los <= cur_omin + 1e-9 and (inner_min - los) > 5e-5) or (
                    his >= cur_omax - 1e-9 and (his - inner_max) > 5e-5
                )
                if strad_0 or strad_15:
                    pr = 100.0 + ws
                elif touch_e:
                    pr = 10.0 + ws
                else:
                    pr = 0.0
            if pr > best_p:
                best_p = pr
                best_i = idx_s
        if best_i < 0 or best_p <= 0.0:
            break
        xlb, xrb, _okb, _lob, _hib, vlb, vrb = sub_list_k.pop(best_i)
        xmb = 0.5 * (xlb + xrb)
        vmb, ok_mb = _eval_exact_kinetic_lfc(xmb)
        if ok_mb:
            inner_min = min(inner_min, vmb)
            inner_max = max(inner_max, vmb)
        for ax, bx, vax, vbx, ok_ends in ((xlb, xmb, vlb, vmb, ok_mb), (xmb, xrb, vmb, vrb, ok_mb)):
            okk, lok, hik = _enclose_kinetic_lfc_subinterval(ax, bx)
            if okk and ok_ends:
                sub_list_k.append([ax, bx, True, min(lok, vax, vbx), max(hik, vax, vbx), vax, vbx])
            elif okk:
                sub_list_k.append([ax, bx, True, lok, hik, vax, vbx])
            else:
                sub_list_k.append([ax, bx, False, -math.inf, math.inf, vax, vbx])

    min_prof_k = _build_2site_profile_at_x(best_min_x, "kin_min") if math.isfinite(best_min_val) else None
    max_prof_k = _build_2site_profile_at_x(best_max_x, "kin_max") if math.isfinite(best_max_val) else None
    if all_inner_pts_converged and all(bool(s[2]) for s in sub_list_k):
        out_min_k = min(float(s[3]) for s in sub_list_k)
        out_max_k = max(float(s[4]) for s in sub_list_k)
        return {
            "certifiedGlobalBounds": True,
            "boundGuarantee": "exact_coupled_kinetic_krawczyk_bnb_1d",
            "minLog2FC": out_min_k,
            "maxLog2FC": out_max_k,
            "innerMinLog2FC": inner_min,
            "innerMaxLog2FC": inner_max,
            "minIsoformProfiles": min_prof_k,
            "maxIsoformProfiles": max_prof_k,
            "allInnerPointsConverged": True,
            "evaluatedSubintervals": len(sub_list_k),
        }
    return {
        "certifiedGlobalBounds": False,
        "boundGuarantee": "sampled_shared_configurations_range_only",
        "minLog2FC": inner_min,
        "maxLog2FC": inner_max,
        "innerMinLog2FC": inner_min,
        "innerMaxLog2FC": inner_max,
        "minIsoformProfiles": min_prof_k,
        "maxIsoformProfiles": max_prof_k,
        "allInnerPointsConverged": bool(all_inner_pts_converged),
        "evaluatedSubintervals": len(sub_list_k),
    }


def _evaluate_1d_coupled_2site_isoform_bounds(
    g_sym: str,
    res_iso: dict[str, Any],
    snap_a: dict[str, Any],
    snap_b: dict[str, Any],
    *,
    tf_lfc_offset: float = 0.0,
) -> dict[str, Any]:
    """Rigorous 1D coupled-equilibrium Moore interval branch-and-bound on `x = p_11 in [max(0, u0+u1-1), min(u0, u1)]`.

    Uses exact convex-potential global Lipschitz-in-log-space radius certification (`eta < sqrt(F_min,0)`) on the connected
    coupled guide component `K_g` (or generalized Krawczyk contraction under `coupled_steady_state_kinetic`) so interior sign
    flips are NEVER missed and global robustness is certified ONLY when the outer enclosure proves sign & 1.5x invariance!
    """
    ambig_pks: list[tuple[str, int, int]] = list(res_iso.get("ambiguousSiteKeys") or [])
    always_pks_set = set(res_iso.get("alwaysSiteKeys") or [])
    u_amb: list[float] = list(res_iso.get("ambiguousSiteAvailabilities") or [])
    surv_formula = str(snap_b["eff_survival_formula"])
    if len(ambig_pks) != 2 or len(u_amb) != 2:
        return {
            "certifiedGlobalBounds": False,
            "boundGuarantee": "sampled_shared_configurations_range_only",
            "minLog2FC": float(res_iso["minLog2FC"]),
            "maxLog2FC": float(res_iso["maxLog2FC"]),
            "innerMinLog2FC": float(res_iso["minLog2FC"]),
            "innerMaxLog2FC": float(res_iso["maxLog2FC"]),
            "evaluatedSubintervals": 0,
        }

    u0, u1 = float(u_amb[0]), float(u_amb[1])
    x_min = max(0.0, u0 + u1 - 1.0)
    x_max = min(u0, u1)
    if x_max - x_min <= 1e-11:
        mid_v = float(res_iso["minLog2FC"])
        return {
            "certifiedGlobalBounds": True,
            "boundGuarantee": "exact_unique_configuration",
            "minLog2FC": mid_v,
            "maxLog2FC": mid_v,
            "innerMinLog2FC": mid_v,
            "innerMaxLog2FC": mid_v,
            "evaluatedSubintervals": 1,
        }
    if surv_formula == "coupled_steady_state_kinetic":
        return _evaluate_1d_coupled_kinetic_2site_krawczyk_bounds(
            g_sym,
            res_iso,
            snap_a,
            snap_b,
            tf_lfc_offset=tf_lfc_offset,
        )
    if str(snap_b.get("eff_close_site_mode") or "none") in COOPERATIVE_CLOSE_SITE_MODES:
        # Delegate non-kinetic cooperative formulas cleanly to exact single-Hamiltonian `evaluate_shared_isoform_lfc_bounds` (`B-02`)
        return {
            "certifiedGlobalBounds": False,
            "boundGuarantee": "sampled_shared_configurations_range_only",
            "minLog2FC": float(res_iso["minLog2FC"]),
            "maxLog2FC": float(res_iso["maxLog2FC"]),
            "innerMinLog2FC": float(res_iso["minLog2FC"]),
            "innerMaxLog2FC": float(res_iso["maxLog2FC"]),
            "delegatedLargeTranscriptome": True,
            "evaluatedSubintervals": 0,
        }

    pk0, pk1 = ambig_pks[0], ambig_pks[1]
    ov_mode = str(snap_b["eff_overlap_mode"])
    st_gap = int(snap_b["eff_steric_gap_nt"])
    cs_mode = str(snap_b["eff_close_site_mode"])
    dp_dx = (1.0, -1.0, -1.0, 1.0)  # derivative of `(p_00, p_10, p_01, p_11)` w.r.t. `x = p_11`

    def _p_vec(xv: float) -> tuple[float, float, float, float]:
        return (
            max(0.0, 1.0 - u0 - u1 + xv),
            max(0.0, u0 - xv),
            max(0.0, u1 - xv),
            max(0.0, xv),
        )

    def _prepare_snap_solver(snap: dict[str, Any]) -> dict[str, Any]:
        g2i_s: dict[str, int] = snap["g2i"]
        gi_t = g2i_s.get(g_sym, -1)
        recs: list[dict[str, Any]] = snap["active_group_records"]
        comps: list[dict[str, Any]] = snap["coupled_components"]
        if gi_t < 0:
            return {"empty": True}

        # Identify all active sites of `gi_t` and classify each site's physical key (`always`, `pk0`, `pk1`)
        g_site_specs: list[tuple[int, int, str, int, int, float, float, int, int]] = []
        # `(rid, spos, tx_m, us_m, ue_m, raw_e, ka_s, ugid, mask_bit_flag)` where flag: -1=always, 0=pk0, 1=pk1, -2=excluded
        for rid, rec in enumerate(recs):
            for spos, gi_s in enumerate(rec["s_gi"]):
                if gi_s != gi_t:
                    continue
                _gn_m, tx_m, us_m, ue_m, _st_m, _ug_m = rec["s_meta"][spos]
                tx_b = tx_m.split(".", 1)[0] if tx_m else ""
                ugid = rid if (len(rec.get("m_shares") or []) > 1 and ue_m <= 0 and ov_mode != "independent") else -1
                if ue_m > 0:
                    pk_s = (tx_b, us_m, ue_m)
                elif ugid >= 0:
                    pk_s = (tx_b, -(ugid + 1), 0)
                else:
                    pk_s = (tx_b, -999999, 0)
                if pk_s == pk0:
                    bflag = 0
                elif pk_s == pk1:
                    bflag = 1
                elif pk_s in always_pks_set:
                    bflag = -1
                else:
                    # Match by coordinate interval alone when `collapse_tx_bucket` collapsed `tx_b`
                    pk_notx = ("", us_m, ue_m)
                    if (pk0[1], pk0[2]) == (us_m, ue_m) and ue_m > 0:
                        bflag = 0
                    elif (pk1[1], pk1[2]) == (us_m, ue_m) and ue_m > 0:
                        bflag = 1
                    elif pk_notx in {(p[1], p[2]) for p in always_pks_set} or any(
                        p[1] == us_m and p[2] == ue_m and ue_m > 0 for p in always_pks_set
                    ):
                        bflag = -1
                    else:
                        bflag = -2
                g_site_specs.append(
                    (rid, spos, tx_m, us_m, ue_m, float(rec["s_raw_eff"][spos]), float(rec["s_ka"][spos]), ugid, bflag)
                )

        target_cids = {cid for cid, comp in enumerate(comps) if int(comp["gi"]) == gi_t}
        # Connected component BFS over bipartite `(coupled_record <-> coupled_component)` starting from `target_cids`
        cached_graph = snap.get("_cached_comp_graph")
        if cached_graph is None:
            comp_to_rids: dict[int, set[int]] = {}
            rid_to_cids: dict[int, set[int]] = {}
            for cid, comp in enumerate(comps):
                rset = {int(rid) for _us, _ue, rid, _sp in comp["entries"]}
                comp_to_rids[cid] = rset
                for rid in rset:
                    rid_to_cids.setdefault(rid, set()).add(cid)
            cached_graph = (comp_to_rids, rid_to_cids)
            snap["_cached_comp_graph"] = cached_graph
        else:
            comp_to_rids, rid_to_cids = cached_graph

        vis_rids: set[int] = set()
        vis_cids: set[int] = set(target_cids)
        bfs_c = list(target_cids)
        head_q = 0
        while head_q < len(bfs_c):
            c_cur = bfs_c[head_q]
            head_q += 1
            for r_nb in comp_to_rids.get(c_cur, ()):
                if r_nb not in vis_rids:
                    vis_rids.add(r_nb)
                    for c_nb in rid_to_cids.get(r_nb, ()):
                        if c_nb not in vis_cids:
                            vis_cids.add(c_nb)
                            bfs_c.append(c_nb)

        k_rids = sorted(vis_rids)
        rid_to_kidx = {rid: i for i, rid in enumerate(k_rids)}
        f_base = [float(recs[rid]["f_free"]) for rid in k_rids]
        f_tots = [float(recs[rid]["f_tot"]) for rid in k_rids]
        u_maxs = [math.log(max(1e-300, ft)) for ft in f_tots]
        u_base_vec = [min(u_maxs[i], math.log(max(1e-300, f_base[i]))) for i in range(len(k_rids))]
        f_ubase = [math.exp(max(-700.0, min(50.0, uc))) for uc in u_base_vec]

        # Prebuild 4 mask subpopulations `(m = 0..3)` for every target coupled component `cid in target_cids`
        target_comp_masks: dict[int, list[tuple[list[int], list[int]]]] = {}
        for cid in sorted(target_cids):
            comp = comps[cid]
            ents = comp["entries"]
            masks_4: list[tuple[list[int], list[int]]] = []
            for m_mask in range(4):
                idxs_m: list[int] = []
                for r_i, (us_e, ue_e, rid_e, spos_e) in enumerate(ents):
                    _gn_m, tx_m, _us_m, _ue_m, _st_m, _ug_m = recs[rid_e]["s_meta"][spos_e]
                    tx_b = tx_m.split(".", 1)[0] if tx_m else ""
                    pk_e = (tx_b, us_e, ue_e)
                    if pk_e == pk0 or (ue_e > 0 and (pk0[1], pk0[2]) == (us_e, ue_e) and (not pk0[0] or pk0[0] == tx_b)):
                        keep_e = bool(m_mask & 1)
                    elif pk_e == pk1 or (ue_e > 0 and (pk1[1], pk1[2]) == (us_e, ue_e) and (not pk1[0] or pk1[0] == tx_b)):
                        keep_e = bool(m_mask & 2)
                    else:
                        keep_e = pk_e in always_pks_set or any(
                            p[1] == us_e and p[2] == ue_e and ue_e > 0 for p in always_pks_set
                        )
                    if keep_e:
                        idxs_m.append(r_i)
                pred_m = _build_subpop_pred_idx(ents, idxs_m, ov_mode, steric_gap_nt=st_gap) if idxs_m else []
                masks_4.append((idxs_m, pred_m))
            target_comp_masks[cid] = masks_4

        other_cids = sorted(vis_cids - target_cids)

        # Cache full baseline gradient across all records on `snap` once so per-gene `g_non_target_ubase` is O(|target_cids|)!
        full_g_ubase_all: list[float] | None = snap.get("_cached_full_g_ubase")
        if full_g_ubase_all is None:
            full_g_ubase_all = [0.0] * len(recs)
            f_all_ub = [
                math.exp(max(-700.0, min(math.log(max(1e-300, float(r_a["f_tot"]))), math.log(max(1e-300, float(r_a["f_free"]))))))
                for r_a in recs
            ]
            for rid_a, r_a in enumerate(recs):
                fc_a = f_all_ub[rid_a]
                ft_a = float(r_a["f_tot"])
                uks_a = r_a.get("unc_ka_list")
                ums_a = r_a.get("unc_mol_list")
                if uks_a is None or ums_a is None:
                    cr_a = r_a["coupled_refs"]
                    uks_a = [r_a["s_ka"][si] for si in range(len(r_a["s_ka"])) if si not in cr_a]
                    ums_a = [r_a["s_mol"][si] for si in range(len(r_a["s_ka"])) if si not in cr_a]
                    r_a["unc_ka_list"] = uks_a
                    r_a["unc_mol_list"] = ums_a
                if _ec.HAS_NUMPY and "_unc_ka_np" not in r_a:
                    r_a["_unc_ka_np"] = _ec.np.asarray(uks_a, dtype=_ec.np.float64)
                    r_a["_unc_mol_np"] = _ec.np.asarray(ums_a, dtype=_ec.np.float64)
                if _ec.HAS_NUMPY and len(uks_a) > 0:
                    kf_np = r_a["_unc_ka_np"] * fc_a
                    bnd_a = float(_ec.np.sum(r_a["_unc_mol_np"] * (kf_np / (1.0 + kf_np))))
                else:
                    bnd_a = math.fsum(ums_a[ui] * ((uks_a[ui] * fc_a) / (1.0 + uks_a[ui] * fc_a)) for ui in range(len(uks_a)))
                full_g_ubase_all[rid_a] = fc_a + bnd_a - ft_a
            for comp_a in comps:
                mg_a = float(comp_a["m_conc"])
                ents_a = comp_a["entries"]
                zf_a = [recs[rid_e]["s_ka"][sp_e] * f_all_ub[rid_e] for _u1, _u2, rid_e, sp_e in ents_a]
                for sp_a in comp_a["subpops"]:
                    wk_a = float(sp_a["weight"])
                    idxs_a = sp_a["indices"]
                    _, th_a = _ec._eval_interval_dp_lnz_and_occupancies(sp_a["pred_idx"], [zf_a[ri] for ri in idxs_a])
                    mw_a = mg_a * wk_a
                    for al_a, ra_a in enumerate(idxs_a):
                        full_g_ubase_all[ents_a[ra_a][2]] += mw_a * th_a[al_a]
            snap["_cached_full_g_ubase"] = full_g_ubase_all

        g_non_target_ubase = [full_g_ubase_all[rid] for rid in k_rids]
        # Subtract default `target_cids` contribution at `f_ubase` and precompute 4 mask contributions at `f_ubase`
        target_g_ubase_m4: list[dict[int, float]] = [{}, {}, {}, {}]
        for cid in sorted(target_cids):
            comp = comps[cid]
            mg_c = float(comp["m_conc"])
            ents = comp["entries"]
            zf_ub = [
                recs[rid]["s_ka"][spos] * (f_ubase[rid_to_kidx[rid]] if rid in rid_to_kidx else float(recs[rid]["f_free"]))
                for _us, _ue, rid, spos in ents
            ]
            for sp_def in comp["subpops"]:
                wk_d = float(sp_def["weight"])
                idxs_d = sp_def["indices"]
                _, th_d = _ec._eval_interval_dp_lnz_and_occupancies(sp_def["pred_idx"], [zf_ub[ri] for ri in idxs_d])
                mw_d = mg_c * wk_d
                for al_d, ra_d in enumerate(idxs_d):
                    ca_d = rid_to_kidx.get(ents[ra_d][2])
                    if ca_d is not None:
                        g_non_target_ubase[ca_d] -= mw_d * th_d[al_d]
            for m_mask in range(4):
                idxs_m, pred_m = target_comp_masks[cid][m_mask]
                if not idxs_m:
                    continue
                _, th_m = _ec._eval_interval_dp_lnz_and_occupancies(pred_m, [zf_ub[ri] for ri in idxs_m])
                gm_map = target_g_ubase_m4[m_mask]
                for al_m, ra_m in enumerate(idxs_m):
                    ca_m = rid_to_kidx.get(ents[ra_m][2])
                    if ca_m is not None:
                        gm_map[ca_m] = gm_map.get(ca_m, 0.0) + mg_c * th_m[al_m]

        s_ubase_m4 = [1.0] * 4
        for m_mask in range(4):
            act_ub: list[tuple[str, int, int, float, float, int, bool]] = []
            for rid, _spos, tx_m, us_m, ue_m, re_s, ka_s, ugid, bflag in g_site_specs:
                if bflag == -2 or (bflag == 0 and not (m_mask & 1)) or (bflag == 1 and not (m_mask & 2)):
                    continue
                f_fr = f_ubase[rid_to_kidx[rid]] if rid in rid_to_kidx else float(recs[rid]["f_free"])
                zs = ka_s * f_fr
                if zs > 0.0:
                    act_ub.append((tx_m, us_m, ue_m, re_s, zs, ugid, True))
            sm_ub, _ = _eval_subpop_survival_and_thetas_from_activities(
                act_ub,
                overlap_mode=ov_mode,
                steric_gap_nt=st_gap,
                survival_formula=surv_formula,
                close_site_mode=cs_mode,
                collapse_tx_bucket=True,
            )
            s_ubase_m4[m_mask] = sm_ub

        return {
            "empty": False,
            "recs": recs,
            "comps": comps,
            "g_site_specs": g_site_specs,
            "k_rids": k_rids,
            "rid_to_kidx": rid_to_kidx,
            "f_base": f_base,
            "f_ubase": f_ubase,
            "f_tots": f_tots,
            "u_maxs": u_maxs,
            "target_cids": sorted(target_cids),
            "target_comp_masks": target_comp_masks,
            "other_cids": other_cids,
            "g_non_target_ubase": g_non_target_ubase,
            "target_g_ubase_m4": target_g_ubase_m4,
            "s_ubase_m4": s_ubase_m4,
            "u_warm": list(u_base_vec),
        }

    ctx_a = _prepare_snap_solver(snap_a)
    ctx_b = _prepare_snap_solver(snap_b)

    def _enclose_state_at_ubase(ctx: dict[str, Any], xl: float, xr: float) -> tuple[bool, float, float]:
        """O(1) Kantorovich/strong-convexity Moore outer enclosure `[s_lo, s_hi]` around `f_ubase` without re-solving background."""
        if ctx.get("empty"):
            return True, 1.0, 1.0
        f_ub: list[float] = ctx["f_ubase"]
        n_k = len(f_ub)
        du_vec = [0.0] * n_k
        if n_k > 0:
            f_min_0 = min(f_ub)
            if f_min_0 <= 1e-30:
                return False, 1.0, 1.0
            sq_fmin = math.sqrt(f_min_0)
            g_nt: list[float] = ctx["g_non_target_ubase"]
            tg_m4: list[dict[int, float]] = ctx["target_g_ubase_m4"]
            p_l = _p_vec(xl)
            p_r = _p_vec(xr)
            # Because `x -> g(u_base, x)` is affine in `x`, `||D_f^{-1/2} g(u_base, x)||_2` attains its maximum on `[xl, xr]` at `xl` or `xr`!
            eta = 0.0
            for pv in (p_l, p_r):
                delta_map: dict[int, float] = {}
                for m_mask in range(4):
                    wm = pv[m_mask]
                    if wm != 0.0:
                        for ik_t, gv_t in tg_m4[m_mask].items():
                            delta_map[ik_t] = delta_map.get(ik_t, 0.0) + wm * gv_t
                sq_sum = 0.0
                for i in range(n_k):
                    gi_v = g_nt[i] + delta_map.get(i, 0.0)
                    sq_sum += (gi_v * gi_v) / f_ub[i]
                eta = max(eta, math.sqrt(sq_sum) + 1e-14)
            if eta >= 0.50 * sq_fmin:
                return False, 1.0, 1.0
            r_star = -sq_fmin * math.log(max(1e-15, 1.0 - eta / sq_fmin))
            du_vec = [r_star / math.sqrt(f_ub[i]) for i in range(n_k)]

        recs = ctx["recs"]
        rid_to_kidx: dict[int, int] = ctx["rid_to_kidx"]
        f_tots: list[float] = ctx["f_tots"]
        s4_lo = [1.0] * 4
        s4_hi = [1.0] * 4
        for m_mask in range(4):
            ibox: list[tuple[str, int, int, float, float, float, int]] = []
            for rid, _spos, tx_m, us_m, ue_m, re_s, ka_s, ugid, bflag in ctx["g_site_specs"]:
                if bflag == -2 or (bflag == 0 and not (m_mask & 1)) or (bflag == 1 and not (m_mask & 2)):
                    continue
                if rid in rid_to_kidx:
                    ik = rid_to_kidx[rid]
                    f0 = f_ub[ik]
                    duc = min(20.0, du_vec[ik])
                    flo = f0 * math.exp(-duc)
                    fhi = min(f_tots[ik], f0 * math.exp(duc))
                else:
                    flo = fhi = float(recs[rid]["f_free"])
                if fhi > 0.0 and ka_s > 0.0:
                    ibox.append((tx_m, us_m, ue_m, re_s, ka_s * flo, ka_s * fhi, ugid))
            slo_m, shi_m = _eval_subpop_survival_interval_from_activity_box(
                ibox,
                overlap_mode=ov_mode,
                steric_gap_nt=st_gap,
                survival_formula=surv_formula,
                close_site_mode=cs_mode,
            )
            s4_lo[m_mask] = slo_m
            s4_hi[m_mask] = shi_m
        p_l = _p_vec(xl)
        p_r = _p_vec(xr)
        s_lo_out = min(math.fsum(p_l[m] * s4_lo[m] for m in range(4)), math.fsum(p_r[m] * s4_lo[m] for m in range(4)))
        s_hi_out = max(math.fsum(p_l[m] * s4_hi[m] for m in range(4)), math.fsum(p_r[m] * s4_hi[m] for m in range(4)))
        return True, max(1e-12, min(1.0, s_lo_out)), max(1e-12, min(1.0, max(s_lo_out, s_hi_out)))

    thr_15 = math.log2(1.5)
    # Fast O(1) certified screen on 4 subintervals around `f_ubase`: succeeds in < 0.05 ms for low/moderate-TPM genes
    # whose LFC variation across `[x_min, x_max]` is tiny and strictly away from `0` and `+/-log2(1.5)`!
    n_fast = 4
    f_pts = [x_min + (x_max - x_min) * (k / float(n_fast)) for k in range(n_fast + 1)]
    fast_ok = True
    fast_los: list[float] = []
    fast_his: list[float] = []
    for k_f in range(n_fast):
        oka_f, salo_f, sahi_f = _enclose_state_at_ubase(ctx_a, f_pts[k_f], f_pts[k_f + 1])
        okb_f, sblo_f, sbhi_f = _enclose_state_at_ubase(ctx_b, f_pts[k_f], f_pts[k_f + 1])
        if not (oka_f and okb_f):
            fast_ok = False
            break
        lo_f = math.log2(sblo_f / sahi_f) + tf_lfc_offset
        hi_f = math.log2(sbhi_f / salo_f) + tf_lfc_offset
        if hi_f - lo_f > 5e-4:
            fast_ok = False
            break
        fast_los.append(lo_f)
        fast_his.append(hi_f)
    if fast_ok and fast_los:
        f_out_min = min(fast_los)
        f_out_max = max(fast_his)
        straddles_0_fast = f_out_min <= 1e-4 and f_out_max >= -1e-4 and not (abs(f_out_min) <= 1e-4 and abs(f_out_max) <= 1e-4)
        straddles_15_fast = (abs(f_out_min) < thr_15 <= abs(f_out_max)) or (abs(f_out_max) < thr_15 <= abs(f_out_min))
        if not straddles_0_fast and not straddles_15_fast:
            sa_ub = ctx_a.get("s_ubase_m4", [1.0] * 4)
            sb_ub = ctx_b.get("s_ubase_m4", [1.0] * 4)
            in_pts = [
                math.log2(
                    max(1e-12, math.fsum(_p_vec(xv)[m] * sb_ub[m] for m in range(4)))
                    / max(1e-12, math.fsum(_p_vec(xv)[m] * sa_ub[m] for m in range(4)))
                )
                + tf_lfc_offset
                for xv in (x_min, 0.5 * (x_min + x_max), x_max)
            ]
            return {
                "certifiedGlobalBounds": True,
                "boundGuarantee": "exact_coupled_interval_bnb_1d",
                "minLog2FC": min(f_out_min, min(in_pts)),
                "maxLog2FC": max(f_out_max, max(in_pts)),
                "innerMinLog2FC": min(in_pts),
                "innerMaxLog2FC": max(in_pts),
                "evaluatedSubintervals": n_fast,
            }

    def _solve_point(ctx: dict[str, Any], xv: float) -> tuple[float, list[float], list[float], list[float]]:
        """Return `(S_gene(xv), f_vec, g_vec, dg_dx_vec)` at exact coupled equilibrium for `x = xv`."""
        p4 = _p_vec(xv)
        if ctx.get("empty"):
            return 1.0, [], [], []
        recs = ctx["recs"]
        comps = ctx["comps"]
        k_rids: list[int] = ctx["k_rids"]
        rid_to_kidx: dict[int, int] = ctx["rid_to_kidx"]
        f_tots: list[float] = ctx["f_tots"]
        u_maxs: list[float] = ctx["u_maxs"]
        n_k = len(k_rids)

        def _eval_grad_hess_dx(u_v: list[float], *, need_hess: bool = True) -> tuple[float, list[float], list[list[float]], list[float]]:
            phi_v = 0.0
            g_v = [0.0] * n_k
            h_m = [[0.0] * n_k for _ in range(n_k)] if need_hess else []
            dx_v = [0.0] * n_k
            f_v = [math.exp(max(-700.0, min(50.0, uc))) for uc in u_v]
            for ik, rid in enumerate(k_rids):
                rec = recs[rid]
                fc = f_v[ik]
                ftc = f_tots[ik]
                uks = rec["unc_ka_list"]
                ums = rec["unc_mol_list"]
                if _ec.HAS_NUMPY and len(uks) > 0:
                    kf_np = rec["_unc_ka_np"] * fc
                    dn_np = 1.0 + kf_np
                    th_np = kf_np / dn_np
                    ms_np = rec["_unc_mol_np"]
                    bnd_u = float(_ec.np.sum(ms_np * th_np))
                    phi_u = (fc - ftc * u_v[ik]) + float(_ec.np.sum(ms_np * _ec.np.log1p(kf_np)))
                    if need_hess:
                        h_m[ik][ik] = fc + float(_ec.np.sum(ms_np * (th_np / dn_np)))
                else:
                    bnd_u = 0.0
                    diag_u = fc
                    phi_u = fc - ftc * u_v[ik]
                    for ui in range(len(uks)):
                        kf = uks[ui] * fc
                        dn = 1.0 + kf
                        th_u = kf / dn
                        ms = ums[ui]
                        bnd_u += ms * th_u
                        if need_hess:
                            diag_u += ms * (th_u / dn)
                        phi_u += ms * (math.log1p(kf) if kf < 1e8 else (math.log(kf) + 1.0 / kf))
                    if need_hess:
                        h_m[ik][ik] = diag_u
                phi_v += phi_u
                g_v[ik] = fc + bnd_u - ftc

            for cid in ctx["other_cids"]:
                comp = comps[cid]
                mg_c = float(comp["m_conc"])
                ents = comp["entries"]
                zf = [
                    recs[rid]["s_ka"][spos] * (f_v[rid_to_kidx[rid]] if rid in rid_to_kidx else float(recs[rid]["f_free"]))
                    for _us, _ue, rid, spos in ents
                ]
                for sp_o in comp["subpops"]:
                    wk = float(sp_o["weight"])
                    idxs_o = sp_o["indices"]
                    mw = mg_c * wk
                    if need_hess:
                        lnz_o, th_o, cov_o = _ec._eval_interval_dp_lnz_occupancies_and_cov(
                            sp_o["pred_idx"], [zf[ri] for ri in idxs_o]
                        )
                        phi_v += mw * lnz_o
                        for al, ra in enumerate(idxs_o):
                            ca = rid_to_kidx.get(ents[ra][2])
                            if ca is None:
                                continue
                            g_v[ca] += mw * th_o[al]
                            for bl, rb in enumerate(idxs_o):
                                cb = rid_to_kidx.get(ents[rb][2])
                                if cb is not None:
                                    h_m[ca][cb] += mw * cov_o[al][bl]
                    else:
                        lnz_o, th_o = _ec._eval_interval_dp_lnz_and_occupancies(
                            sp_o["pred_idx"], [zf[ri] for ri in idxs_o]
                        )
                        phi_v += mw * lnz_o
                        for al, ra in enumerate(idxs_o):
                            ca = rid_to_kidx.get(ents[ra][2])
                            if ca is not None:
                                g_v[ca] += mw * th_o[al]

            for cid in ctx["target_cids"]:
                comp = comps[cid]
                mg_c = float(comp["m_conc"])
                ents = comp["entries"]
                zf = [
                    recs[rid]["s_ka"][spos] * (f_v[rid_to_kidx[rid]] if rid in rid_to_kidx else float(recs[rid]["f_free"]))
                    for _us, _ue, rid, spos in ents
                ]
                masks_4 = ctx["target_comp_masks"][cid]
                for m_mask in range(4):
                    idxs_m, pred_m = masks_4[m_mask]
                    if not idxs_m:
                        continue
                    wm = p4[m_mask]
                    mw = mg_c * wm
                    d_mw = mg_c * dp_dx[m_mask]
                    if need_hess and wm > 0.0:
                        lnz_m, th_m, cov_m = _ec._eval_interval_dp_lnz_occupancies_and_cov(
                            pred_m, [zf[ri] for ri in idxs_m]
                        )
                        phi_v += mw * lnz_m
                        for al, ra in enumerate(idxs_m):
                            ca = rid_to_kidx.get(ents[ra][2])
                            if ca is None:
                                continue
                            dx_v[ca] += d_mw * th_m[al]
                            g_v[ca] += mw * th_m[al]
                            for bl, rb in enumerate(idxs_m):
                                cb = rid_to_kidx.get(ents[rb][2])
                                if cb is not None:
                                    h_m[ca][cb] += mw * cov_m[al][bl]
                    else:
                        lnz_m, th_m = _ec._eval_interval_dp_lnz_and_occupancies(
                            pred_m, [zf[ri] for ri in idxs_m]
                        )
                        phi_v += mw * lnz_m
                        for al, ra in enumerate(idxs_m):
                            ca = rid_to_kidx.get(ents[ra][2])
                            if ca is None:
                                continue
                            dx_v[ca] += d_mw * th_m[al]
                            if wm > 0.0:
                                g_v[ca] += mw * th_m[al]
            return phi_v, g_v, h_m, dx_v

        u_cur = list(ctx["u_warm"])
        g_fin = [0.0] * n_k
        dx_fin = [0.0] * n_k
        if n_k > 0:
            for _it in range(25):
                phi_c, g_c, h_c, dx_c = _eval_grad_hess_dx(u_cur, need_hess=True)
                g_fin = g_c
                dx_fin = dx_c
                gnorm = max((abs(v) for v in g_c), default=0.0)
                if gnorm <= 1e-13:
                    break
                du = _ec._solve_spd_linear_system_cholesky(h_c, [-v for v in g_c])
                mdu = max((abs(v) for v in du), default=0.0)
                alp = min(1.0, 10.0 / mdu) if mdu > 10.0 else 1.0
                acc_u: list[float] | None = None
                for _ls in range(18):
                    ut = [min(u_maxs[i], max(-700.0, u_cur[i] + alp * du[i])) for i in range(n_k)]
                    phi_t, g_t, _, dx_t = _eval_grad_hess_dx(ut, need_hess=False)
                    tnorm = max((abs(v) for v in g_t), default=0.0)
                    d_der = math.fsum(g_c[i] * (ut[i] - u_cur[i]) for i in range(n_k))
                    if tnorm < gnorm or tnorm <= 1e-13 or (d_der < 0.0 and phi_t <= phi_c + 1e-4 * d_der):
                        acc_u = ut
                        g_fin = g_t
                        dx_fin = dx_t
                        break
                    alp *= 0.5
                if acc_u is None:
                    break
                u_cur = acc_u
            ctx["u_warm"] = list(u_cur)

        f_fin = [min(f_tots[i], math.exp(u_cur[i])) for i in range(n_k)]
        # Evaluate gene survival `S_gene(xv) = sum_{m=0}^3 p_m(xv) * S_m(f_fin)`
        s_tot = 0.0
        for m_mask in range(4):
            wm = p4[m_mask]
            if wm <= 1e-15:
                continue
            act_m: list[tuple[str, int, int, float, float, int, bool]] = []
            for rid, _spos, tx_m, us_m, ue_m, re_s, ka_s, ugid, bflag in ctx["g_site_specs"]:
                if bflag == -2:
                    continue
                if bflag == 0 and not (m_mask & 1):
                    continue
                if bflag == 1 and not (m_mask & 2):
                    continue
                f_fr = f_fin[rid_to_kidx[rid]] if rid in rid_to_kidx else float(recs[rid]["f_free"])
                zs = ka_s * f_fr
                if zs > 0.0:
                    act_m.append((tx_m, us_m, ue_m, re_s, zs, ugid, True))
            sm, _ = _eval_subpop_survival_and_thetas_from_activities(
                act_m,
                overlap_mode=ov_mode,
                steric_gap_nt=st_gap,
                survival_formula=surv_formula,
                close_site_mode=cs_mode,
                collapse_tx_bucket=True,
            )
            s_tot += wm * sm
        return max(1e-12, min(1.0, s_tot)), f_fin, g_fin, dx_fin

    def _enclose_state_on_subinterval(ctx: dict[str, Any], xl: float, xr: float) -> tuple[bool, float, float, float]:
        """Return `(certified, s_mid, s_outer_lo, s_outer_hi)` on `[xl, xr]` via strong-convexity log-radius + Moore box."""
        xm = 0.5 * (xl + xr)
        hw = 0.5 * (xr - xl)
        s_mid, f_m, g_m, dx_m = _solve_point(ctx, xm)
        if ctx.get("empty"):
            return True, 1.0, 1.0, 1.0
        n_k = len(f_m)
        du_vec = [0.0] * n_k
        if n_k > 0:
            f_min_0 = min(f_m)
            if f_min_0 <= 1e-30:
                return False, s_mid, s_mid, s_mid
            sq_fmin = math.sqrt(f_min_0)
            norm_plus = math.sqrt(math.fsum(((g_m[i] + hw * dx_m[i]) ** 2) / f_m[i] for i in range(n_k)))
            norm_minus = math.sqrt(math.fsum(((g_m[i] - hw * dx_m[i]) ** 2) / f_m[i] for i in range(n_k)))
            eta = max(norm_plus, norm_minus) + 1e-14
            if eta >= 0.99 * sq_fmin:
                return False, s_mid, s_mid, s_mid
            r_star = -sq_fmin * math.log(max(1e-15, 1.0 - eta / sq_fmin))
            du_vec = [r_star / math.sqrt(f_m[i]) for i in range(n_k)]

        recs = ctx["recs"]
        rid_to_kidx: dict[int, int] = ctx["rid_to_kidx"]
        f_tots: list[float] = ctx["f_tots"]
        s4_lo = [1.0] * 4
        s4_hi = [1.0] * 4
        for m_mask in range(4):
            ibox: list[tuple[str, int, int, float, float, float, int]] = []
            for rid, _spos, tx_m, us_m, ue_m, re_s, ka_s, ugid, bflag in ctx["g_site_specs"]:
                if bflag == -2:
                    continue
                if bflag == 0 and not (m_mask & 1):
                    continue
                if bflag == 1 and not (m_mask & 2):
                    continue
                if rid in rid_to_kidx:
                    ik = rid_to_kidx[rid]
                    f0 = f_m[ik]
                    duc = min(20.0, du_vec[ik])
                    flo = f0 * math.exp(-duc)
                    fhi = min(f_tots[ik], f0 * math.exp(duc))
                else:
                    flo = fhi = float(recs[rid]["f_free"])
                if fhi > 0.0 and ka_s > 0.0:
                    ibox.append((tx_m, us_m, ue_m, re_s, ka_s * flo, ka_s * fhi, ugid))
            slo_m, shi_m = _eval_subpop_survival_interval_from_activity_box(
                ibox,
                overlap_mode=ov_mode,
                steric_gap_nt=st_gap,
                survival_formula=surv_formula,
                close_site_mode=cs_mode,
            )
            s4_lo[m_mask] = slo_m
            s4_hi[m_mask] = shi_m

        p_l = _p_vec(xl)
        p_r = _p_vec(xr)
        s_lo_end = min(
            math.fsum(p_l[m] * s4_lo[m] for m in range(4)),
            math.fsum(p_r[m] * s4_lo[m] for m in range(4)),
        )
        s_hi_end = max(
            math.fsum(p_l[m] * s4_hi[m] for m in range(4)),
            math.fsum(p_r[m] * s4_hi[m] for m in range(4)),
        )
        return True, s_mid, max(1e-12, min(s_mid, s_lo_end)), max(s_mid, min(1.0, s_hi_end))

    def _eval_exact_lfc(xv: float) -> float:
        sa_v, _, _, _ = _solve_point(ctx_a, xv)
        sb_v, _, _, _ = _solve_point(ctx_b, xv)
        return math.log2(sb_v / sa_v) + tf_lfc_offset

    # Initial 8-subinterval uniform partition (`9` exact coupled equilibrium evaluations + 8 interval enclosures)
    n_init = 8
    pts = [x_min + (x_max - x_min) * (k / float(n_init)) for k in range(n_init + 1)]
    pt_lfcs = [_eval_exact_lfc(xv) for xv in pts]
    inner_min = min(pt_lfcs)
    inner_max = max(pt_lfcs)

    # Subinterval list: `[xl, xr, cert_ok, lfc_lo, lfc_hi]`
    sub_list: list[list[Any]] = []
    for k in range(n_init):
        xl_k, xr_k = pts[k], pts[k + 1]
        ok_a, sa_m, sa_lo, sa_hi = _enclose_state_on_subinterval(ctx_a, xl_k, xr_k)
        ok_b, sb_m, sb_lo, sb_hi = _enclose_state_on_subinterval(ctx_b, xl_k, xr_k)
        lfc_m = math.log2(sb_m / sa_m) + tf_lfc_offset
        if lfc_m < inner_min:
            inner_min = lfc_m
        if lfc_m > inner_max:
            inner_max = lfc_m
        if ok_a and ok_b:
            lo_k = min(pt_lfcs[k], pt_lfcs[k + 1], lfc_m, math.log2(sb_lo / sa_hi) + tf_lfc_offset)
            hi_k = max(pt_lfcs[k], pt_lfcs[k + 1], lfc_m, math.log2(sb_hi / sa_lo) + tf_lfc_offset)
            sub_list.append([xl_k, xr_k, True, lo_k, hi_k, pt_lfcs[k], pt_lfcs[k + 1]])
        else:
            sub_list.append([xl_k, xr_k, False, -math.inf, math.inf, pt_lfcs[k], pt_lfcs[k + 1]])

    # Adaptive branch-and-bound refinement (up to 64 splits) prioritizing uncertified or boundary-straddling intervals
    for _split in range(64):
        best_idx = -1
        best_prio = -1.0
        cur_out_min = min(s[3] for s in sub_list)
        cur_out_max = max(s[4] for s in sub_list)
        for idx_s, (xl_s, xr_s, ok_s, lo_s, hi_s, _vl, _vr) in enumerate(sub_list):
            if xr_s - xl_s <= 1e-8:
                continue
            if not ok_s:
                prio = 1e6 + (xr_s - xl_s)
            else:
                width_s = hi_s - lo_s
                if width_s <= 2e-5:
                    continue
                straddles_sign = (lo_s <= 1e-4 and hi_s >= -1e-4) and not (inner_min < -1e-4 and inner_max > 1e-4)
                straddles_15 = (
                    (abs(lo_s) < thr_15 <= abs(hi_s)) or (abs(hi_s) < thr_15 <= abs(lo_s))
                )
                touches_ext = (lo_s <= cur_out_min + 1e-9 and (inner_min - lo_s) > 2e-5) or (
                    hi_s >= cur_out_max - 1e-9 and (hi_s - inner_max) > 2e-5
                )
                if straddles_sign or straddles_15:
                    prio = 100.0 + width_s
                elif touches_ext:
                    prio = 10.0 + width_s
                else:
                    prio = 0.0
            if prio > best_prio:
                best_prio = prio
                best_idx = idx_s
        if best_idx < 0 or best_prio <= 0.0:
            break
        xl_b, xr_b, _ok_b, _lo_b, _hi_b, vl_b, vr_b = sub_list.pop(best_idx)
        xm_b = 0.5 * (xl_b + xr_b)
        vm_b = _eval_exact_lfc(xm_b)
        if vm_b < inner_min:
            inner_min = vm_b
        if vm_b > inner_max:
            inner_max = vm_b
        for a_x, b_x, va_x, vb_x in ((xl_b, xm_b, vl_b, vm_b), (xm_b, xr_b, vm_b, vr_b)):
            ok_1, sa_1, salo_1, sahi_1 = _enclose_state_on_subinterval(ctx_a, a_x, b_x)
            ok_2, sb_1, sblo_1, sbhi_1 = _enclose_state_on_subinterval(ctx_b, a_x, b_x)
            lm_1 = math.log2(sb_1 / sa_1) + tf_lfc_offset
            if lm_1 < inner_min:
                inner_min = lm_1
            if lm_1 > inner_max:
                inner_max = lm_1
            if ok_1 and ok_2:
                lo_1 = min(va_x, vb_x, lm_1, math.log2(sblo_1 / sahi_1) + tf_lfc_offset)
                hi_1 = max(va_x, vb_x, lm_1, math.log2(sbhi_1 / salo_1) + tf_lfc_offset)
                sub_list.append([a_x, b_x, True, lo_1, hi_1, va_x, vb_x])
            else:
                sub_list.append([a_x, b_x, False, -math.inf, math.inf, va_x, vb_x])

    all_cert = all(bool(s[2]) for s in sub_list)
    if all_cert:
        out_min = min(float(s[3]) for s in sub_list)
        out_max = max(float(s[4]) for s in sub_list)
        return {
            "certifiedGlobalBounds": True,
            "boundGuarantee": "exact_coupled_interval_bnb_1d",
            "minLog2FC": out_min,
            "maxLog2FC": out_max,
            "innerMinLog2FC": inner_min,
            "innerMaxLog2FC": inner_max,
            "evaluatedSubintervals": len(sub_list),
        }
    return {
        "certifiedGlobalBounds": False,
        "boundGuarantee": "sampled_shared_configurations_range_only",
        "minLog2FC": inner_min,
        "maxLog2FC": inner_max,
        "innerMinLog2FC": inner_min,
        "innerMaxLog2FC": inner_max,
        "evaluatedSubintervals": len(sub_list),
    }


def evaluate_gene_counterfactual_channels(
    sites_a: list[list[Any]] | None,
    sites_b: list[list[Any]] | None,
    p_lfc: float,
    p_set: set[str],
    sib_set: set[str],
    *,
    utr_isoform_profiles_gene: list[dict[str, Any]] | None = None,
    mirna_families_by_guide: dict[str, tuple[str, ...]] | None = None,
    baseline_subpop_calibration_gene: dict[str, Any] | None = None,
    survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    overlap_mode: str = "competitive",
    steric_gap_nt: int = 0,
    close_site_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    return_recon_error: bool = False,
    fast_point_only: bool = False,
) -> tuple[float, float, float, float] | tuple[float, float, float, float, float]:
    """Compute potential-outcomes survival attribution `(perturbed_lfc, sibling_lfc, other_lfc, nonlinear_interaction_lfc[, recon_err_lfc])`.

    Guarantees:
      1. Uses exact non-negative binding activities `z_m = K_a * f_free_m >= 0` across all channels so hybrid counterfactual
         channel states `(B,A,A)`, `(A,B,A)`, `(A,A,B)` preserve physical site partition functions (`sum theta_m < 1` always!).
      2. Evaluates `S_AAA = S(A,A,A)` and `S_BBB = S(B,B,B)` through the identical `_eval_subpop_survival_and_thetas_from_activities`
         physics engine as `run_continuous_langmuir_simulation` (including calibrated unrepressed isoform synthesis weights
         `(w_r / S_ref_r) / Z_0` under `coupled_steady_state_kinetic` and `fam:*` owner keys for sequence-backed UTRs).
      3. `nonlinear_interaction_lfc = log2(S_BBB / S_AAA) - (pert_lfc + sib_lfc + other_lfc)` reflects ONLY genuine multi-channel
         non-additive interaction; endpoint reconstruction discrepancy `recon_err_lfc = p_lfc - log2(S_BBB / S_AAA)` is separated!
    """
    list_a = sites_a or []
    list_b = sites_b or []
    if not list_a and not list_b:
        return (0.0, 0.0, 0.0, 0.0, p_lfc) if return_recon_error else (0.0, 0.0, 0.0, 0.0)
    if fast_point_only and p_set:
        if not any((bool(e) and str(e[0]) in p_set) for e in list_a) and not any(
            (bool(e) and str(e[0]) in p_set) for e in list_b
        ):
            return (0.0, 0.0, p_lfc, 0.0, 0.0) if return_recon_error else (0.0, 0.0, p_lfc, 0.0)

    map_a = _index_serialized_cf_entries(list_a)
    map_b = _index_serialized_cf_entries(list_b)
    union_keys = sorted(set(map_a.keys()) | set(map_b.keys()))
    if not union_keys:
        return (0.0, 0.0, 0.0, 0.0, p_lfc) if return_recon_error else (0.0, 0.0, 0.0, 0.0)

    meta_union: list[tuple[str, str, int, int, float, float]] = []
    for uk in union_keys:
        src = map_b.get(uk) or map_a[uk]
        meta_union.append((uk[0], src[0], src[1], src[2], src[3], src[4]))

    def _owner_keys_cf(m_guide: str) -> tuple[str, ...]:
        fams_cf = (mirna_families_by_guide or {}).get(m_guide, ())
        if fams_cf:
            return (f"guide:{m_guide}", *(f"fam:{fk}" for fk in fams_cf))
        return (f"guide:{m_guide}",)

    use_kin_cal = (
        survival_formula == "coupled_steady_state_kinetic"
        and isinstance(baseline_subpop_calibration_gene, dict)
    )
    subpop_specs: list[tuple[float, list[int]]] = []
    has_explicit_utr = bool(utr_isoform_profiles_gene)
    unrep_w = 0.0
    if utr_isoform_profiles_gene:
        cal_ents_cf = (
            baseline_subpop_calibration_gene.get("entries")
            if (
                use_kin_cal
                and baseline_subpop_calibration_gene is not None
                and baseline_subpop_calibration_gene.get("mode") == "explicit"
                and len(baseline_subpop_calibration_gene.get("entries") or []) == len(utr_isoform_profiles_gene)
            )
            else None
        )
        z0_cf = (
            max(1e-12, float(baseline_subpop_calibration_gene.get("z0", 1.0)))
            if (cal_ents_cf is not None and baseline_subpop_calibration_gene is not None)
            else 1.0
        )
        grouped_u: dict[tuple[int, ...], float] = {}
        raw_sh_sum = 0.0
        for idx_ie, iso_e in enumerate(utr_isoform_profiles_gene):
            sh = max(0.0, float(iso_e["expressionShare"]))
            raw_sh_sum += sh
            if sh <= 1e-12:
                continue
            s_ref_ie = max(1e-12, float(cal_ents_cf[idx_ie]["survivalA"])) if cal_ents_cf is not None else 1.0
            eff_wt_ie = (sh / s_ref_ie) / z0_cf if cal_ents_cf is not None else sh
            ret_u = [
                k_i
                for k_i, (_mn, tx_m, us_c, ue_c, _ug, _re) in enumerate(meta_union)
                if _ec._isoform_entry_retains_site(
                    iso_e,
                    us_c,
                    ue_c,
                    tx_m,
                    site_owner_keys=_owner_keys_cf(_mn),
                    all_gene_entries=utr_isoform_profiles_gene,
                )
            ]
            if ret_u:
                tup_u = tuple(ret_u)
                grouped_u[tup_u] = grouped_u.get(tup_u, 0.0) + eff_wt_ie
            else:
                unrep_w += eff_wt_ie
        rem_raw_sh = max(0.0, 1.0 - raw_sh_sum)
        if rem_raw_sh > 1e-12:
            unrep_w += (rem_raw_sh / z0_cf) if cal_ents_cf is not None else rem_raw_sh
        for tup_u, w_u in grouped_u.items():
            subpop_specs.append((w_u, list(tup_u)))
    elif use_kin_cal and baseline_subpop_calibration_gene is not None and baseline_subpop_calibration_gene.get("mode") == "quantile":
        u_vals_u = [x[4] for x in meta_union]
        cal_ivs_cf = baseline_subpop_calibration_gene.get("intervals") or [[0.0, 1.0, 1.0]]
        z0_q_cf = max(1e-12, float(baseline_subpop_calibration_gene.get("z0", 1.0)))
        pt_set_cf = {0.0, 1.0} | {max(0.0, min(1.0, round(uv, 12))) for uv in u_vals_u if uv > 1e-12}
        for iv_c in cal_ivs_cf:
            pt_set_cf.add(max(0.0, min(1.0, round(float(iv_c[0]), 12))))
            pt_set_cf.add(max(0.0, min(1.0, round(float(iv_c[1]), 12))))
        bpts_cf = sorted(pt_set_cf)
        grouped_q_cf: dict[tuple[int, ...], float] = {}
        for q_lo, q_hi in zip(bpts_cf[:-1], bpts_cf[1:]):
            w_q = q_hi - q_lo
            if w_q <= 1e-14:
                continue
            s_ref_q = 1.0
            q_mid = 0.5 * (q_lo + q_hi)
            for iv_c in cal_ivs_cf:
                if float(iv_c[0]) - 1e-12 <= q_mid <= float(iv_c[1]) + 1e-12:
                    s_ref_q = max(1e-12, float(iv_c[2]))
                    break
            eff_wt_q = (w_q / s_ref_q) / z0_q_cf
            idxs_lv = [k_i for k_i, uv in enumerate(u_vals_u) if uv >= q_hi - 1e-11]
            if idxs_lv:
                tup_q = tuple(idxs_lv)
                grouped_q_cf[tup_q] = grouped_q_cf.get(tup_q, 0.0) + eff_wt_q
            else:
                unrep_w += eff_wt_q
        for tup_q, w_u in grouped_q_cf.items():
            subpop_specs.append((w_u, list(tup_q)))
    else:
        u_vals_u = [x[4] for x in meta_union]
        if max(u_vals_u) - min(u_vals_u) <= 1e-9:
            u0 = max(0.0, min(1.0, u_vals_u[0]))
            if u0 > 1e-12:
                subpop_specs.append((u0, list(range(len(union_keys)))))
        else:
            uniq_lvls: list[float] = []
            for uv in sorted(u_vals_u):
                if uv <= 1e-12:
                    continue
                if not uniq_lvls or (uv - uniq_lvls[-1]) > 1e-11:
                    uniq_lvls.append(min(1.0, uv))
            prev_lv = 0.0
            for lv in uniq_lvls:
                wd = lv - prev_lv
                prev_lv = lv
                if wd <= 1e-12:
                    continue
                idxs_lv = [k_i for k_i, uv in enumerate(u_vals_u) if uv >= lv - 1e-11]
                if idxs_lv:
                    subpop_specs.append((wd, idxs_lv))
        pos_w_sum = math.fsum(wt for wt, _jl in subpop_specs)
        unrep_w = max(0.0, 1.0 - pos_w_sum)

    chan_of_k = [
        0 if uk[0] in p_set else (1 if uk[0] in sib_set else 2)
        for uk in union_keys
    ]

    active_ks: set[int] = set()
    for _wt, j_list in subpop_specs:
        active_ks.update(j_list)

    def _chan_activity_unchanged(ch_target: int) -> bool:
        for k_i in active_ks:
            if chan_of_k[k_i] != ch_target:
                continue
            uk = union_keys[k_i]
            ra = map_a.get(uk)
            rb = map_b.get(uk)
            va = ra[5] if ra is not None else 0.0
            vb = rb[5] if rb is not None else 0.0
            if abs(vb - va) > 1e-14:
                return False
            if (ra is not None and rb is not None) and (abs(ra[4] - rb[4]) > 1e-14 or ra[7] != rb[7]):
                return False
        return True

    pert_unchanged = _chan_activity_unchanged(0)
    sib_unchanged = _chan_activity_unchanged(1)
    other_unchanged = _chan_activity_unchanged(2)

    if pert_unchanged and sib_unchanged and other_unchanged and not return_recon_error:
        return 0.0, 0.0, 0.0, 0.0

    # Precompile invariant 1D component topology per subpopulation once across all 4 channel states (`0.0` ULP!)
    _can_precomp_kin_cf = bool(
        overlap_mode == "competitive"
        and survival_formula in {"steady_state_kinetic_rate", "coupled_steady_state_kinetic"}
        and close_site_mode in {"boltzmann_cooperative", "boltzmann_cooperative_13nt"}
    )
    _cf_precomp_subpops: list[tuple[float, list[tuple[Any, ...]]] | None] = []
    if _can_precomp_kin_cf:
        _clash_cf = resolve_effective_steric_clash_gap_nt(steric_gap_nt, close_site_mode)
        _reach_cf = resolve_interaction_horizon_nt(steric_gap_nt, close_site_mode)
        _min_coop_cf = max((_clash_cf + 1) if _clash_cf > 0 else 0, 8)
        _cfac_cf = COOP_CATALYTIC_BURST_BOLTZMANN
        for _wt_p, _jl_p in subpop_specs:
            _by_tx_p: dict[str, list[tuple[int, int, int, float, int]]] = {}
            _ok_p = True
            for _pos_j, _ki in enumerate(_jl_p):
                _uk = union_keys[_ki]
                _ra = map_a.get(_uk)
                _rb = map_b.get(_uk)
                _src = _rb if _rb is not None else _ra
                if _src is None or int(_src[2]) <= 0 or int(_src[1]) > int(_src[2]):
                    _ok_p = False
                    break
                if (_ra is not None and not _ra[7]) or (_rb is not None and not _rb[7]):
                    _ok_p = False
                    break
                if _ra is not None and _rb is not None and abs(float(_ra[4]) - float(_rb[4])) > 1e-14:
                    _ok_p = False
                    break
                _tb = "" if has_explicit_utr else (str(_src[0]).split(".", 1)[0] if _src[0] else "")
                _rt_k = math.pow(2.0, min(4.5, max(0.0, float(_src[4])))) - 1.0
                _by_tx_p.setdefault(_tb, []).append((int(_src[1]), int(_src[2]), _ki, _rt_k, _pos_j))
            if not _ok_p:
                _cf_precomp_subpops.append(None)
                continue
            _ne_tx_p = [_tk for _tk in _by_tx_p if _tk]
            if len(_ne_tx_p) == 1 and "" in _by_tx_p:
                _by_tx_p[_ne_tx_p[0]].extend(_by_tx_p.pop(""))
            _ops_p: list[tuple[Any, ...]] = []
            for _tx_items in _by_tx_p.values():
                _bs = sorted(_tx_items, key=lambda x: (x[0], x[1], x[4]))
                _cc = [_bs[0]]
                _ce = _bs[0][1]
                _cl = []
                for _nx in _bs[1:]:
                    if _nx[0] <= _ce + _reach_cf:
                        _cc.append(_nx)
                        if _nx[1] > _ce:
                            _ce = _nx[1]
                    else:
                        _cl.append(_cc)
                        _cc = [_nx]
                        _ce = _nx[1]
                _cl.append(_cc)
                for _comp_p in _cl:
                    if len(_comp_p) == 1:
                        _x0 = _comp_p[0]
                        _ops_p.append(("s1", _x0[2], _x0[3]))
                    elif len(_comp_p) == 2:
                        _se = sorted(_comp_p, key=lambda x: (x[1], x[0], x[4]))
                        _a0, _a1 = _se[0], _se[1]
                        _gp = _a1[0] - _a0[1] - 1
                        _om = cooperative_boltzmann_factor(_gp, steric_gap_nt=_clash_cf, close_site_mode=close_site_mode)
                        _bw = (_cfac_cf * (_a0[3] + _a1[3])) if (_om > 0.0 and _min_coop_cf <= _gp <= 35) else 0.0
                        _ops_p.append(("s2", _a0[2], _a0[3], _a1[2], _a1[3], _om, _bw))
                    else:
                        _se = sorted(_comp_p, key=lambda x: (x[1], x[0], x[4]))
                        _sp_c = [(_x[0], _x[1]) for _x in _se]
                        _tp_c = compile_transfer_matrix_topology(_sp_c, _clash_cf, True)
                        _ops_p.append(("sm", _sp_c, _tp_c, tuple(_x[2] for _x in _se), tuple(_x[3] for _x in _se)))
            _cf_precomp_subpops.append((_wt_p, _ops_p))
    else:
        _cf_precomp_subpops = [None] * len(subpop_specs)

    _surv_floor_cf = math.pow(2.0, -4.5)

    def _eval_cf_surv_only(use_b_for_chan: tuple[bool, bool, bool]) -> float:
        s_acc = unrep_w
        for idx_sp_cf, (wt, j_list) in enumerate(subpop_specs):
            pre_sp = _cf_precomp_subpops[idx_sp_cf]
            if pre_sp is not None:
                _wt_c, ops_c = pre_sp
                rate_sum = 0.0
                for op in ops_c:
                    kind = op[0]
                    if kind == "s1":
                        k0, rt0 = op[1], op[2]
                        rc0 = map_b.get(union_keys[k0]) if use_b_for_chan[chan_of_k[k0]] else map_a.get(union_keys[k0])
                        z0 = float(rc0[5]) if (rc0 is not None and rc0[5] > 0.0) else 0.0
                        if z0 > 0.0:
                            rate_sum += rt0 * (z0 / (1.0 + z0))
                    elif kind == "s2":
                        k0, rt0, k1, rt1, om2, bw2 = op[1], op[2], op[3], op[4], op[5], op[6]
                        rc0 = map_b.get(union_keys[k0]) if use_b_for_chan[chan_of_k[k0]] else map_a.get(union_keys[k0])
                        rc1 = map_b.get(union_keys[k1]) if use_b_for_chan[chan_of_k[k1]] else map_a.get(union_keys[k1])
                        z0 = float(rc0[5]) if (rc0 is not None and rc0[5] > 0.0) else 0.0
                        z1 = float(rc1[5]) if (rc1 is not None and rc1[5] > 0.0) else 0.0
                        z01 = om2 * z0 * z1
                        inv_z = 1.0 / (1.0 + z0 + z1 + z01)
                        rate_sum += rt0 * ((z0 + z01) * inv_z) + rt1 * ((z1 + z01) * inv_z)
                        if bw2 > 0.0 and z01 > 0.0:
                            rate_sum += bw2 * (z01 * inv_z)
                    else:
                        sp_c, tp_c, kis_c, rts_c = op[1], op[2], op[3], op[4]
                        z_c = [
                            (float(rc_m[5]) if (rc_m is not None and rc_m[5] > 0.0) else 0.0)
                            for k_m in kis_c
                            for rc_m in ((map_b.get(union_keys[k_m]) if use_b_for_chan[chan_of_k[k_m]] else map_a.get(union_keys[k_m])),)
                        ]
                        _lnz, th_c, _cov, adj_c = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                            sp_c,
                            z_c,
                            steric_gap_nt=steric_gap_nt,
                            close_site_mode=close_site_mode,
                            compute_cov=False,
                            compute_adjacent_pairs=True,
                            precompiled_topology=tp_c,
                        )
                        for loc_i, th_v in enumerate(th_c):
                            if th_v > 0.0:
                                rate_sum += rts_c[loc_i] * th_v
                        if adj_c:
                            for (qa, rb), p_ab in adj_c.items():
                                if p_ab > 0.0:
                                    rate_sum += COOP_CATALYTIC_BURST_BOLTZMANN * (rts_c[qa] + rts_c[rb]) * p_ab
                s_sp = max(_surv_floor_cf, min(1.0, 1.0 / (1.0 + max(0.0, rate_sum))))
                s_acc += wt * s_sp
                continue
            act_items: list[tuple[str, int, int, float, float, int, bool]] = []
            for k_i in j_list:
                ch = chan_of_k[k_i]
                uk = union_keys[k_i]
                rec_s = map_b.get(uk) if use_b_for_chan[ch] else map_a.get(uk)
                if rec_s is None or rec_s[5] <= 0.0:
                    continue
                act_items.append((rec_s[0], rec_s[1], rec_s[2], rec_s[4], rec_s[5], rec_s[6], rec_s[7]))
            s_sp, _ = _eval_subpop_survival_and_thetas_from_activities(
                act_items,
                overlap_mode=overlap_mode,
                steric_gap_nt=steric_gap_nt,
                survival_formula=survival_formula,
                close_site_mode=close_site_mode,
                collapse_tx_bucket=has_explicit_utr,
            )
            s_acc += wt * s_sp
        return max(0.01, min(1.0, s_acc))

    s_aaa = _eval_cf_surv_only((False, False, False))
    s_bbb = s_aaa if (pert_unchanged and sib_unchanged and other_unchanged) else _eval_cf_surv_only((True, True, True))

    if pert_unchanged:
        pert_lfc = 0.0
    elif sib_unchanged and other_unchanged:
        pert_lfc = math.log2(s_bbb / s_aaa)
    else:
        pert_lfc = math.log2(_eval_cf_surv_only((True, False, False)) / s_aaa)

    if sib_unchanged:
        sib_lfc = 0.0
    elif pert_unchanged and other_unchanged:
        sib_lfc = math.log2(s_bbb / s_aaa)
    else:
        sib_lfc = math.log2(_eval_cf_surv_only((False, True, False)) / s_aaa)

    if other_unchanged:
        other_lfc = 0.0
    elif pert_unchanged and sib_unchanged:
        other_lfc = math.log2(s_bbb / s_aaa)
    else:
        other_lfc = math.log2(_eval_cf_surv_only((False, False, True)) / s_aaa)

    cf_total_lfc = math.log2(s_bbb / s_aaa)
    nonlin_lfc = cf_total_lfc - (pert_lfc + sib_lfc + other_lfc)
    if abs(nonlin_lfc) <= 1e-13:
        nonlin_lfc = 0.0
    recon_err_lfc = p_lfc - cf_total_lfc
    if abs(recon_err_lfc) <= 1e-13:
        recon_err_lfc = 0.0
    if return_recon_error:
        return pert_lfc, sib_lfc, other_lfc, nonlin_lfc, recon_err_lfc
    return pert_lfc, sib_lfc, other_lfc, nonlin_lfc


def _compute_component_frechet_width(
    entries: list[tuple[int, int, int, int]],
    u_list: list[float],
    overlap_mode: str,
) -> float:
    """Compute max pairwise Fréchet–Hoeffding co-occurrence interval width `min(u_i, u_j) - max(0, u_i + u_j - 1)` across overlapping distinct sites."""
    m_len = len(entries)
    max_w = 0.0
    for i in range(m_len):
        us_i, ue_i, _ri, _si = entries[i]
        ui = u_list[i]
        for j in range(i + 1, m_len):
            us_j, ue_j, _rj, _sj = entries[j]
            if (us_i, ue_i) == (us_j, ue_j) and overlap_mode == "exact_coordinate_only":
                continue
            overlaps = (us_i == us_j and ue_i == ue_j) if overlap_mode == "exact_coordinate_only" else (max(us_i, us_j) <= min(ue_i, ue_j))
            if not overlaps:
                continue
            uj = u_list[j]
            hi_f = min(ui, uj)
            lo_f = max(0.0, ui + uj - 1.0)
            w_ij = max(0.0, hi_f - lo_f)
            if w_ij > max_w:
                max_w = w_ij
    return max_w


def _build_component_isoform_subpopulations(
    gene_symbol: str,
    entries: list[tuple[int, int, int, int]],
    full_pred_idx: list[int],
    overlap_mode: str,
    active_group_records: list[dict[str, Any]],
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None,
    site_isoform_ratios: dict[str, dict[str, float]] | None,
    steric_gap_nt: int = 0,
) -> tuple[list[dict[str, Any]], str]:
    """Decompose a steric component into disjoint transcript sub-populations carrying identical active site subsets.

    Retains explicit `utr_isoform_profiles` whenever `gene_symbol in utr_isoform_profiles`, even if `siteIsoformRatios`
    also contains consistent or unrelated site entries for `gene_symbol` (contradictions already raise `ValueError` in
    `resolve_site_availability_for_gene`).
    """
    _ = site_isoform_ratios
    m_len = len(entries)
    u_list = [float(active_group_records[rid]["s_air"][spos]) for _us, _ue, rid, spos in entries]

    if utr_isoform_profiles is not None and gene_symbol in utr_isoform_profiles:
        iso_entries = utr_isoform_profiles[gene_symbol]
        grouped_weights: dict[tuple[int, ...], float] = {}
        for iso_e in iso_entries:
            sh = float(iso_e["expressionShare"])
            if sh <= 1e-12:
                continue
            retained_r: list[int] = []
            for r_i, (_us_e, _ue_e, rid_e, spos_e) in enumerate(entries):
                rec_e = active_group_records[rid_e]
                _gn_m, tx_m, us_clean_m, ue_m, _st_m, _ug_m = rec_e["s_meta"][spos_e]
                if _ec._isoform_entry_retains_site(
                    iso_e,
                    us_clean_m,
                    ue_m,
                    tx_m,
                    site_owner_keys=rec_e.get("owner_keys"),
                    all_gene_entries=iso_entries,
                ):
                    retained_r.append(r_i)
            if retained_r:
                tup_r = tuple(retained_r)
                grouped_weights[tup_r] = grouped_weights.get(tup_r, 0.0) + sh

        if grouped_weights:
            subpops_exp: list[dict[str, Any]] = []
            for tup_r, w_val in sorted(grouped_weights.items(), key=lambda kv: (-kv[1], kv[0])):
                idx_list = list(tup_r)
                subpops_exp.append(
                    {
                        "weight": w_val,
                        "indices": idx_list,
                        "local_pos": {r_idx: loc_i for loc_i, r_idx in enumerate(idx_list)},
                        "pred_idx": _build_subpop_pred_idx(entries, idx_list, overlap_mode, steric_gap_nt=steric_gap_nt),
                        "z_sub": [0.0] * len(idx_list),
                    }
                )
            return subpops_exp, "explicit_utr_isoform_profiles"

    # Approximate co-occurrence strictly for marginal site availabilities (when explicit transcript profiles are absent):
    if max(u_list) - min(u_list) <= 1e-9:
        u0 = u_list[0]
        idxs_all = list(range(m_len))
        return (
            [
                {
                    "weight": u0,
                    "indices": idxs_all,
                    "local_pos": {r: r for r in idxs_all},
                    "pred_idx": full_pred_idx,
                    "z_sub": [0.0] * m_len,
                }
            ],
            "uniform_single_population",
        )

    # Marginal site availabilities only (siteIsoformRatios or reference default_site_air):
    # canonical nested monotonic tandem-APA co-occurrence approximation (telescoping sorted availability levels).
    sorted_unique_u: list[float] = []
    for uv in sorted(u_list):
        if uv <= 1e-12:
            continue
        if not sorted_unique_u or (uv - sorted_unique_u[-1]) > 1e-11:
            sorted_unique_u.append(uv)
    subpops_nested: list[dict[str, Any]] = []
    prev_alpha = 0.0
    for alpha in sorted_unique_u:
        w_delta = alpha - prev_alpha
        prev_alpha = alpha
        if w_delta <= 1e-12:
            continue
        idx_list = [r_i for r_i, uv in enumerate(u_list) if uv >= alpha - 1e-11]
        if not idx_list:
            continue
        subpops_nested.append(
            {
                "weight": w_delta,
                "indices": idx_list,
                "local_pos": {r_idx: loc_i for loc_i, r_idx in enumerate(idx_list)},
                "pred_idx": _build_subpop_pred_idx(entries, idx_list, overlap_mode, steric_gap_nt=steric_gap_nt),
                "z_sub": [0.0] * len(idx_list),
            }
        )
    return subpops_nested, "nested_tandem_apa_monotonic"
