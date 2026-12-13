"""Closed-system AGO2 grand-canonical coupled Langmuir-Boltzmann equilibrium & steady-state kinetic mRNA solver."""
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
    '_effective_continuous_ago2_occupancy',
    '_eval_interval_dp_lnz_occupancies_and_cov',
    '_eval_interval_dp_lnz_occupancies_and_jacobian',
    '_eval_interval_dp_occupancies',
    '_eval_interval_dp_occupancies_and_jacobian',
    '_interval_dp_marginal_ratio_ba',
    '_logaddexp_pair',
    '_solve_1d_langmuir_free_guide',
    '_solve_linear_system_m_matrix',
    '_solve_spd_linear_system_cholesky',
    'compile_coupled_transcriptome_solver',
    'run_continuous_langmuir_simulation',
    'simulate_expression_profile',
    'solve_dose_grid_lfc_from_coupled_snapshot',
]

def _solve_1d_langmuir_free_guide(
    mol_site: Any,
    eff_ka: Any,
    f_tot: float,
    x_init: float | None = None,
) -> tuple[float, int]:
    """Solve x + sum(mol_site * eff_ka * x / (1 + eff_ka * x)) = f_tot to machine precision (< 1e-14)."""
    if f_tot <= 0.0:
        return 0.0, 0
    lo_x = 0.0
    hi_x = f_tot
    steps = 0
    x = min(hi_x, max(lo_x, float(x_init) if x_init is not None else 0.5 * f_tot))
    if _ec.HAS_NUMPY and not isinstance(mol_site, list):
        for _ in range(20):
            steps += 1
            kx = eff_ka * x
            denom = 1.0 + kx
            bound = float(_ec.np.sum(mol_site * kx / denom))
            res = x + bound - f_tot
            if res < 0.0:
                lo_x = max(lo_x, x)
            else:
                hi_x = min(hi_x, x)
            if abs(res) <= 1e-14 * max(1.0, f_tot) or (hi_x - lo_x) <= 1e-15 * max(1.0, f_tot):
                return x, steps
            deriv = 1.0 + float(_ec.np.sum(mol_site * eff_ka / (denom * denom)))
            x_new = x - res / deriv
            x = x_new if (lo_x < x_new < hi_x) else 0.5 * (lo_x + hi_x)
        for _ in range(30):
            steps += 1
            mid = 0.5 * (lo_x + hi_x)
            kx = eff_ka * mid
            if mid + float(_ec.np.sum(mol_site * kx / (1.0 + kx))) < f_tot:
                lo_x = mid
            else:
                hi_x = mid
        return 0.5 * (lo_x + hi_x), steps

    # Pure-Python safeguarded Newton + bisection (identical equations & tolerance to NumPy path)
    n_sites = len(mol_site)
    for _ in range(20):
        steps += 1
        bound = 0.0
        deriv = 1.0
        for i in range(n_sites):
            ki = eff_ka[i]
            kx_i = ki * x
            dn_i = 1.0 + kx_i
            ms_i = mol_site[i]
            bound += ms_i * kx_i / dn_i
            deriv += ms_i * ki / (dn_i * dn_i)
        res = x + bound - f_tot
        if res < 0.0:
            lo_x = max(lo_x, x)
        else:
            hi_x = min(hi_x, x)
        if abs(res) <= 1e-14 * max(1.0, f_tot) or (hi_x - lo_x) <= 1e-15 * max(1.0, f_tot):
            return x, steps
        x_new = x - res / deriv
        x = x_new if (lo_x < x_new < hi_x) else 0.5 * (lo_x + hi_x)
    for _ in range(30):
        steps += 1
        mid = 0.5 * (lo_x + hi_x)
        bound = math.fsum(mol_site[i] * (eff_ka[i] * mid) / (1.0 + eff_ka[i] * mid) for i in range(n_sites))
        if mid + bound < f_tot:
            lo_x = mid
        else:
            hi_x = mid
    return 0.5 * (lo_x + hi_x), steps


def _logaddexp_pair(a: float, b: float) -> float:
    """Overflow-free `ln(exp(a) + exp(b))` supporting `-math.inf`."""
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    if a >= b:
        return a + math.log1p(math.exp(b - a))
    return b + math.log1p(math.exp(a - b))


def _eval_interval_dp_occupancies(pred_idx: list[int], z_vals: list[float]) -> list[float]:
    """Exact log-domain scaled 1D transfer-matrix marginal site occupancies (`0 <= theta_r <= 1`, overflow-free for arbitrary chain length)."""
    m = len(z_vals)
    if m == 0:
        return []
    if m == 1:
        z0 = z_vals[0]
        if z0 <= 0.0:
            return [0.0]
        if z0 < 1e100:
            return [z0 / (1.0 + z0)]
        return [1.0]
    if m == 2 and pred_idx[1] == 0:
        z0 = z_vals[0] if z_vals[0] > 0.0 else 0.0
        z1 = z_vals[1] if z_vals[1] > 0.0 else 0.0
        if z0 < 1e100 and z1 < 1e100:
            inv_d = 1.0 / (1.0 + z0 + z1)
            return [z0 * inv_d, z1 * inv_d]
    max_z = max(z_vals)
    if max_z <= 0.0:
        return [0.0] * m
    if max_z < 1e100 and all(p == 0 for p in pred_idx):
        s_pos = [z if z > 0.0 else 0.0 for z in z_vals]
        inv_d = 1.0 / (1.0 + math.fsum(s_pos))
        return [z * inv_d for z in s_pos]
    if m <= 24 and max_z < 1e6:
        part = [1.0] * (m + 1)
        q_prob_lin = [1.0] * (m + 1)
        p_prob_lin = [0.0] * (m + 1)
        for r in range(1, m + 1):
            zr = z_vals[r - 1]
            if zr <= 0.0:
                part[r] = part[r - 1]
            else:
                pr = pred_idx[r - 1]
                a_v = part[r - 1]
                b_v = zr * part[pr]
                tot_v = a_v + b_v
                part[r] = tot_v
                inv_tot = 1.0 / tot_v
                q_prob_lin[r] = a_v * inv_tot
                p_prob_lin[r] = b_v * inv_tot
        w_lin = [0.0] * (m + 1)
        w_lin[m] = 1.0
        th_lin = [0.0] * m
        for r in range(m, 0, -1):
            wr = w_lin[r]
            pr = pred_idx[r - 1]
            th_r = wr * p_prob_lin[r]
            th_lin[r - 1] = th_r
            w_lin[r - 1] += wr * q_prob_lin[r]
            w_lin[pr] += th_r
        return th_lin

    l_part = [0.0] * (m + 1)
    q_prob = [1.0] * (m + 1)
    p_prob = [0.0] * (m + 1)
    for r in range(1, m + 1):
        zr = z_vals[r - 1]
        pr = pred_idx[r - 1]
        if zr <= 0.0:
            l_part[r] = l_part[r - 1]
            q_prob[r] = 1.0
            p_prob[r] = 0.0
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
    return thetas


def _interval_dp_marginal_ratio_ba(pred_idx: list[int], z_vals: list[float], target_pos: int) -> float:
    """Return exact `B / A in (0, 1]` where `Z_m(z_target) = A + B * z_target`, computed in log-space without overflow."""
    m = len(z_vals)
    if m <= 1:
        return 1.0
    if m == 2 and pred_idx[1] == 0:
        zo = z_vals[1 - target_pos]
        if zo <= 0.0:
            return 1.0
        if zo < 1e100:
            return 1.0 / (1.0 + zo)
        return 0.0
    max_z = max(z_vals)
    if max_z <= 0.0:
        return 1.0
    if max_z < 1e100 and all(p == 0 for p in pred_idx):
        z_oth = math.fsum(z_vals[i] for i in range(m) if i != target_pos and z_vals[i] > 0.0)
        return 1.0 / (1.0 + z_oth)
    if m <= 24 and max_z < 1e6:
        a_dp = [1.0] * (m + 1)
        b_dp = [0.0] * (m + 1)
        for r in range(1, m + 1):
            pr = pred_idx[r - 1]
            idx0 = r - 1
            if idx0 == target_pos:
                a_dp[r] = a_dp[r - 1]
                b_dp[r] = a_dp[pr]
            else:
                zr = z_vals[idx0]
                if zr <= 0.0:
                    a_dp[r] = a_dp[r - 1]
                    b_dp[r] = b_dp[r - 1]
                else:
                    a_dp[r] = a_dp[r - 1] + zr * a_dp[pr]
                    b_dp[r] = b_dp[r - 1] + (zr * b_dp[pr] if pr > target_pos else 0.0)
        return min(1.0, max(0.0, b_dp[m] / a_dp[m]))

    l_a = [0.0] * (m + 1)
    l_b = [-math.inf] * (m + 1)
    for r in range(1, m + 1):
        pr = pred_idx[r - 1]
        idx0 = r - 1
        if idx0 == target_pos:
            l_a[r] = l_a[r - 1]
            l_b[r] = l_a[pr]
        else:
            zr = z_vals[idx0]
            if zr <= 0.0:
                l_a[r] = l_a[r - 1]
                l_b[r] = l_b[r - 1]
            else:
                ln_zr = math.log(zr)
                l_a[r] = _logaddexp_pair(l_a[r - 1], ln_zr + l_a[pr])
                inc_b = (ln_zr + l_b[pr]) if (pr > target_pos and l_b[pr] > -math.inf) else -math.inf
                l_b[r] = _logaddexp_pair(l_b[r - 1], inc_b)
    if l_b[m] == -math.inf:
        return 0.0
    return math.exp(min(0.0, l_b[m] - l_a[m]))


def _eval_interval_dp_lnz_occupancies_and_cov(
    pred_idx: list[int],
    z_vals: list[float],
) -> tuple[float, list[float], list[list[float]]]:
    """Return `(ln Z, thetas, cov_mat)` where `cov_mat[a][b] = Cov(I_a, I_b) = d(theta_a)/d(ln z_b)` via bounded probability propagation."""
    m = len(z_vals)
    if m == 0:
        return 0.0, [], []
    if m == 1:
        z0 = max(0.0, z_vals[0])
        dn = 1.0 + z0
        th0 = z0 / dn
        ln_z = math.log1p(z0) if z0 < 1e8 else (math.log(z0) + 1.0 / z0)
        return ln_z, [th0], [[th0 / dn]]
    if all(p == 0 for p in pred_idx):
        l_tot = 0.0
        for zv in z_vals:
            if zv > 0.0:
                l_tot = _logaddexp_pair(l_tot, math.log(zv))
        thetas_mut = [math.exp(math.log(zv) - l_tot) if zv > 0.0 else 0.0 for zv in z_vals]
        cov_mut = [
            [(thetas_mut[a] * (1.0 - thetas_mut[a]) if a == b else (-thetas_mut[a] * thetas_mut[b])) for b in range(m)]
            for a in range(m)
        ]
        return l_tot, thetas_mut, cov_mut

    l_part = [0.0] * (m + 1)
    q_prob = [1.0] * (m + 1)
    p_prob = [0.0] * (m + 1)
    for r in range(1, m + 1):
        zr = z_vals[r - 1]
        pr = pred_idx[r - 1]
        if zr <= 0.0:
            l_part[r] = l_part[r - 1]
            q_prob[r] = 1.0
            p_prob[r] = 0.0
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

    cov_mat = [[0.0] * m for _ in range(m)]
    for b in range(m):
        if z_vals[b] <= 0.0:
            continue
        dl_part = [0.0] * (m + 1)
        dp_prob = [0.0] * (m + 1)
        for r in range(1, m + 1):
            pr = pred_idx[r - 1]
            qr = q_prob[r]
            p_r = p_prob[r]
            inc_u = dl_part[pr] + (1.0 if (r - 1) == b else 0.0)
            dl_r = qr * dl_part[r - 1] + p_r * inc_u
            dl_part[r] = dl_r
            dp_prob[r] = p_r * (inc_u - dl_r)
        dw_state = [0.0] * (m + 1)
        for r in range(m, 0, -1):
            wr = w_state[r]
            dwr = dw_state[r]
            pr = pred_idx[r - 1]
            p_r = p_prob[r]
            qr = q_prob[r]
            dpr = dp_prob[r]
            dth = dwr * p_r + wr * dpr
            cov_mat[r - 1][b] = dth
            dw_state[r - 1] += dwr * qr - wr * dpr
            dw_state[pr] += dth
    return l_part[m], thetas, cov_mat


def _eval_interval_dp_occupancies_and_jacobian(
    pred_idx: list[int],
    z_vals: list[float],
) -> tuple[list[float], list[list[float]]]:
    """Return exact occupancies `theta` and exact Jacobian `d(theta_a)/d(z_b)` without partition-sum overflow."""
    m = len(z_vals)
    if m == 0:
        return [], []
    _ln_zm, thetas, cov_mat = _eval_interval_dp_lnz_occupancies_and_cov(pred_idx, z_vals)
    jac = [[0.0] * m for _ in range(m)]
    has_zero_z = any(zv <= 0.0 for zv in z_vals)
    l_part: list[float] = []
    q_prob: list[float] = []
    p_prob: list[float] = []
    w_state: list[float] = []
    if has_zero_z:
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
        for r in range(m, 0, -1):
            wr = w_state[r]
            pr = pred_idx[r - 1]
            w_state[r - 1] += wr * q_prob[r]
            w_state[pr] += wr * p_prob[r]

    for b in range(m):
        zb = z_vals[b]
        if zb > 0.0:
            inv_zb = 1.0 / zb
            for a in range(m):
                jac[a][b] = cov_mat[a][b] * inv_zb
        else:
            dl_z = [0.0] * (m + 1)
            dp_z = [0.0] * (m + 1)
            for r in range(1, m + 1):
                pr = pred_idx[r - 1]
                if (r - 1) == b:
                    step_b = math.exp(l_part[pr] - l_part[r])
                    dl_z[r] = dl_z[r - 1] + step_b
                    dp_z[r] = step_b
                else:
                    qr = q_prob[r]
                    p_r = p_prob[r]
                    dl_r = qr * dl_z[r - 1] + p_r * dl_z[pr]
                    dl_z[r] = dl_r
                    dp_z[r] = p_r * (dl_z[pr] - dl_r)
            dw_z = [0.0] * (m + 1)
            for r in range(m, 0, -1):
                wr = w_state[r]
                dwr = dw_z[r]
                pr = pred_idx[r - 1]
                p_r = p_prob[r]
                qr = q_prob[r]
                dpr = dp_z[r]
                dth = dwr * p_r + wr * dpr
                jac[r - 1][b] = dth
                dw_z[r - 1] += dwr * qr - wr * dpr
                dw_z[pr] += dth
    return thetas, jac


def _eval_interval_dp_lnz_occupancies_and_jacobian(
    pred_idx: list[int],
    z_vals: list[float],
) -> tuple[float, list[float], list[list[float]]]:
    """Return `(ln Z, thetas, d_theta/d_z)` for the 1D non-overlapping interval transfer-matrix partition function."""
    m = len(z_vals)
    if m == 0:
        return 0.0, [], []
    ln_zm, _th, _cov = _eval_interval_dp_lnz_occupancies_and_cov(pred_idx, z_vals)
    thetas, jac = _eval_interval_dp_occupancies_and_jacobian(pred_idx, z_vals)
    return ln_zm, thetas, jac


def _solve_spd_linear_system_cholesky(hess: list[list[float]], rhs: list[float]) -> list[float]:
    """Solve `hess @ delta = rhs` for symmetric positive-definite occupancy-covariance Hessian `hess` (NumPy or pure Python)."""
    HAS_NUMPY, np = _ec.HAS_NUMPY, _ec.np
    n = len(rhs)
    if n == 0:
        return []
    if n == 1:
        return [rhs[0] / max(1e-30, hess[0][0])]
    if HAS_NUMPY and getattr(np, "asarray", None) is not None:
        arr_h = np.asarray(hess, dtype=np.float64)
        arr_h = 0.5 * (arr_h + arr_h.T)
        arr_b = np.asarray(rhs, dtype=np.float64)
        try:
            chol_l = np.linalg.cholesky(arr_h)
            y_sol = np.linalg.solve(chol_l, arr_b)
            x_sol = np.linalg.solve(chol_l.T, y_sol)
            return [float(v) for v in x_sol.tolist()]
        except np.linalg.LinAlgError:
            return [float(v) for v in np.linalg.solve(arr_h, arr_b).tolist()]

    # Exact pure-Python Cholesky decomposition H = L L^T with pivoted Gaussian elimination fallback
    sym_h = [[0.5 * (hess[i][j] + hess[j][i]) for j in range(n)] for i in range(n)]
    low = [[0.0] * n for _ in range(n)]
    chol_ok = True
    for i in range(n):
        for j in range(i + 1):
            s_acc = sym_h[i][j] - math.fsum(low[i][k] * low[j][k] for k in range(j))
            if i == j:
                if s_acc <= 1e-30:
                    chol_ok = False
                    break
                low[i][j] = math.sqrt(s_acc)
            else:
                low[i][j] = s_acc / low[j][j]
        if not chol_ok:
            break
    if chol_ok:
        y_vec = [0.0] * n
        for i in range(n):
            y_vec[i] = (rhs[i] - math.fsum(low[i][k] * y_vec[k] for k in range(i))) / low[i][i]
        x_vec = [0.0] * n
        for i in range(n - 1, -1, -1):
            x_vec[i] = (y_vec[i] - math.fsum(low[k][i] * x_vec[k] for k in range(i + 1, n))) / low[i][i]
        return x_vec

    aug = [list(sym_h[i]) + [rhs[i]] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        piv_val = aug[col][col]
        if abs(piv_val) <= 1e-30:
            continue
        for r in range(col + 1, n):
            fac = aug[r][col] / piv_val
            if fac == 0.0:
                continue
            row_c = aug[col]
            row_r = aug[r]
            for c_k in range(col, n + 1):
                row_r[c_k] -= fac * row_c[c_k]
    sol = [0.0] * n
    for r in range(n - 1, -1, -1):
        s_val = aug[r][n] - math.fsum(aug[r][c_k] * sol[c_k] for c_k in range(r + 1, n))
        sol[r] = s_val / (aug[r][r] if abs(aug[r][r]) > 1e-30 else 1.0)
    return sol


_solve_linear_system_m_matrix = _solve_spd_linear_system_cholesky


def _effective_continuous_ago2_occupancy(active_fraction: float, *, measured: bool, fixed_loaded: bool = False) -> float:
    if fixed_loaded:
        return min(1.0, max(1e-9, active_fraction))
    if measured:
        return min(0.999, max(1e-9, active_fraction))
    raw_fraction = min(1.0, max(0.05, active_fraction))
    # Smooth saturation for assumed fractions. Measured fractions use the branch above.
    ceiling, beta = 0.9225, 240.0
    z = beta * (ceiling - raw_fraction)
    softplus = max(z, 0.0) + math.log1p(math.exp(-abs(z)))
    return max(0.05, ceiling - softplus / beta)


def run_continuous_langmuir_simulation(
    conn: sqlite3.Connection,
    mirna_weights: dict[str, float],
    mrna_profile: dict[str, dict[str, Any]],
    gene_ranks: dict[str, int],
    *,
    max_mirna_molecules: int,
    max_mrna_molecules: int,
    active_mirna_fraction: float,
    repression_strength: float = DEFAULT_REPRESSION_STRENGTH,
    compete: bool | None = None,
    loading_competition: bool | None = None,
    target_depletion: bool | None = None,
    site_overlap_mode: str | None = None,
    mode_label: str | None = None,
    base_mirna_weight_sum: float | None = None,
    raw_mirna_weights: dict[str, float] | None = None,
    target_accessible_fractions: dict[str, float] | None = None,
    continuous_survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    coupled_kinetic_calibration_mode: str = DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    is_baseline_state: bool = False,
    baseline_subpop_calibration_by_gene: dict[str, dict[str, Any]] | None = None,
    close_site_interaction_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    steric_exclusion_gap_nt: int | None = None,
    unindexed_guide_background_sink: float | None = None,
    unindexed_guide_background_sink_mode: str = DEFAULT_BACKGROUND_SINK_MODE,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    extra_sites_by_mirna: dict[str, list[tuple[str, str, int, int, str, float, float, float]]] | None = None,
    replace_db_for_mirnas: set[str] | None = None,
    fixed_loaded_risc_by_mirna: dict[str, float] | None = None,
    observed_cellular_occupancy_measured: bool = False,
    post_binding_efficacy_mode: str = DEFAULT_POST_BINDING_EFFICACY_MODE,
    masked_target_mirnas: set[str] | None = None,
    masked_site_keys: set[tuple[str, str, int, int]] | None = None,
    physical_site_affinity_bound_mode: str = "adopted",
    physical_site_affinity_overrides: dict[tuple[str, str, int, int], tuple[float, float | None]] | None = None,
    include_coupled_snapshot: bool = False,
    only_coupled_snapshot: bool = False,
    collect_adopted_site_details: bool = False,
    include_match_rows: bool = True,
    point_prediction_only: bool = False,
    skip_cf_sites: bool = False,
    cf_only_for_genes: set[str] | None = None,
    skip_isoform_bounds_and_alloc: bool = False,
    skip_per_mirna_gene_maps: bool = False,
    input_type: str = "ngs",
    apo_ago2_turnover_ratio: float = DEFAULT_APO_AGO2_TURNOVER_RATIO,
    cds_decoy_demand_fraction: float = 0.0,
    nonconserved_seed_sponge_fraction: float = 0.0,
    tissue_code: str | None = None,
    local_accessibility_mode: str = "off",
    cds_sponge_overlap_mode: str = "non_overlapping_r07",
    initial_f_free_by_guide: dict[str, float] | None = None,
    _skip_initial_solve_for_compiler: bool = False,
) -> tuple[list[dict[str, Any]], set[str], dict[str, Any], dict[str, float]]:
    """Guide-conserving coupled mass-action site-occupancy model with guide-specific affinities & transcript-level survival."""
    HAS_NUMPY, np = _ec.HAS_NUMPY, _ec.np
    phys_cfg = _ec.resolve_continuous_physics_config(
        mode_label,
        compete=compete,
        loading_competition=loading_competition,
        target_depletion=target_depletion,
        site_overlap_mode=site_overlap_mode,
        continuous_survival_formula=continuous_survival_formula,
        close_site_interaction_mode=close_site_interaction_mode,
        steric_exclusion_gap_nt=steric_exclusion_gap_nt,
    )
    mode_name = str(phys_cfg["mode_name"])
    use_loading_comp = bool(phys_cfg["loading_competition"])
    use_target_dep = bool(phys_cfg["target_depletion"])
    eff_overlap_mode = str(phys_cfg["site_overlap_mode"])
    eff_survival_formula = str(phys_cfg["continuous_survival_formula"])
    eff_cal_mode = _ec.parse_coupled_kinetic_calibration_mode(coupled_kinetic_calibration_mode)
    eff_close_site_mode = str(phys_cfg["close_site_interaction_mode"])
    eff_steric_gap_nt = int(phys_cfg["steric_exclusion_gap_nt"])
    eff_post_binding_mode = _ec.parse_post_binding_efficacy_mode(post_binding_efficacy_mode)
    eff_skip_db_mirnas: set[str] | None = None
    if replace_db_for_mirnas or masked_target_mirnas:
        eff_skip_db_mirnas = set(replace_db_for_mirnas or ()) | set(masked_target_mirnas or ())

    bg_sink_cap = (
        DEFAULT_UNINDEXED_GUIDE_BACKGROUND_SINK_CAPACITY
        if unindexed_guide_background_sink is None
        else max(0.0, float(unindexed_guide_background_sink))
    )
    bg_sink_mode = _ec.parse_background_sink_mode(unindexed_guide_background_sink_mode)
    rep_mode_label = (
        "biochemical_kd_transcript_multiplicative_survival"
        if eff_survival_formula == "multiplicative_destabilization"
        else (
            "biochemical_kd_transcript_coupled_kinetic_steady_state_survival"
            if eff_survival_formula == "coupled_steady_state_kinetic"
            else (
                "biochemical_kd_transcript_kinetic_rate_survival"
                if eff_survival_formula == "steady_state_kinetic_rate"
                else "biochemical_kd_transcript_additive_log_survival"
            )
        )
    )

    req_active_frac = float(active_mirna_fraction)
    f_eff = _effective_continuous_ago2_occupancy(
        req_active_frac,
        measured=observed_cellular_occupancy_measured,
        fixed_loaded=fixed_loaded_risc_by_mirna is not None,
    )
    active_frac_capped = False

    genes = sorted(mrna_profile.keys())
    g2i = {g: idx for idx, g in enumerate(genes)}
    tot_tpm = math.fsum(max(0.0, float(mrna_profile[g]["original_tpm"])) for g in genes) or 1.0
    m_conc_list = [max(0.0, float(mrna_profile[g]["original_tpm"])) / tot_tpm for g in genes]

    for state in mrna_profile.values():
        state["matched"] = 0
        state["repression_sum"] = 0.0
        state["repression_by_mirna"] = {}
        state["bound_ago2_per_mrna"] = 0.0
        state["bound_ago2_by_mirna"] = {}
        state["continuous_surviving_fraction"] = 1.0
        state["survival_bounds"] = (1.0, 1.0, 1.0, 1.0, 0.0)
        state["counterfactual_sites"] = []
        state["remaining"] = int(state["virtual_count"])

    cur_w_sum = math.fsum(max(0.0, float(v)) for v in mirna_weights.values())
    empty_cov_summary = {
        "guideSpecificCoveredGuides": 0,
        "familyFallbackCoveredGuides": 0,
        "predictedTargetsUnexpressedGuides": 0,
        "unindexedNoSiteGuides": 0,
        "guideSpecificCoveredWeightPct": 0.0,
        "familyFallbackCoveredWeightPct": 0.0,
        "predictedTargetsUnexpressedWeightPct": 0.0,
        "unindexedNoSiteWeightPct": 0.0,
        "directGuideIndexedSharePct": 0.0,
        "familyFallbackIndexedSharePct": 0.0,
        "predictedTargetsUnexpressedSharePct": 0.0,
        "unindexedNoSiteSharePct": 0.0,
        "sub200CpmGuideCount": 0,
        "sub200CpmRawSharePct": None,
        "sub200CpmCalibratedWeightPct": None,
        "below200CpmRawSharePct": None,
        "below200CpmCalibratedSharePct": None,
    }
    if cur_w_sum <= 0.0 or not genes:
        return [], set(), {
            "matching_mode": mode_name,
            "loading_competition": use_loading_comp,
            "target_depletion": use_target_dep,
            "site_overlap_mode": eff_overlap_mode,
            "continuousSurvivalFormula": eff_survival_formula,
            "closeSiteInteractionMode": eff_close_site_mode,
            "stericExclusionGapNt": eff_steric_gap_nt,
            "unindexedGuideBackgroundSinkCapacity": round(bg_sink_cap, 6),
            "unindexedGuideBackgroundSinkMode": bg_sink_mode,
            "rank_coupling_beta": "not_applicable",
            "repression_mode": rep_mode_label,
            "requested_active_mirna_fraction": round(req_active_frac, 6),
            "realized_active_mirna_fraction": round(f_eff, 6),
            "active_mirna_fraction_capped": active_frac_capped,
            "proposals": 0,
            "rejections": 0,
            "unmatched_mirna_molecules": 0,
            "blocking_pairs_checked": 0,
            "blocking_pairs": 0,
            "saturated_genes": 0,
            "loadedAgo2PerMrna": 0.0,
            "sequesteredAgo2PerMrna": 0.0,
            "boundAgo2PerMrna": 0.0,
            "backgroundSinkBoundAgo2PerMrna": 0.0,
            "unindexedBackgroundBoundAgo2PerMrna": 0.0,
            "freeAgo2PerMrna": 0.0,
            "massConservationApplicable": bool(use_target_dep),
            "massConservationConverged": True if use_target_dep else "not_applicable",
            "massConservationMaxError": 0.0 if use_target_dep else "not_applicable",
            "mrnaSteadyStateApplicable": bool(use_target_dep and eff_survival_formula == "coupled_steady_state_kinetic"),
            "mrnaSteadyStateConverged": (
                True if (use_target_dep and eff_survival_formula == "coupled_steady_state_kinetic") else "not_applicable"
            ),
            "mrnaSteadyStateMaxResidual": (
                0.0 if (use_target_dep and eff_survival_formula == "coupled_steady_state_kinetic") else "not_applicable"
            ),
            "coupledSystemConverged": True if use_target_dep else "not_applicable",
            "coupledKineticCalibrationMode": eff_cal_mode if eff_survival_formula == "coupled_steady_state_kinetic" else "not_applicable",
            "solverNumericalGuaranteeScope": "log_domain_scaled_transfer_matrix_all_finite_verified",
            "coupledSolverIterations": 0,
            "isoformCooccurrenceMode": "uniform_single_population",
            "frechetUnidentifiableComponentCount": 0,
            "maxFrechetCooccurrenceWidth": 0.0,
            "geneIsoformCooccurrenceAmbiguousCount": 0,
            "maxGeneSurvivalFrechetWidth": 0.0,
            "activePhysicalSiteCount": 0,
            "competitiveSharedLociCount": 0,
            "partialOverlapComponentCount": 0,
            "ago2PoolCoverageSummary": empty_cov_summary,
            "perGuideAgo2PerMrna": {},
        }, {}

    ref_w_sum = (
        float(base_mirna_weight_sum)
        if (base_mirna_weight_sum is not None and float(base_mirna_weight_sum) > 0.0)
        else cur_w_sum
    )
    rho = float(max_mirna_molecules) / float(max(1, max_mrna_molecules))
    # Continuous steady-state AGO2 loading + apo-AGO2 turnover equation (`tau = d_apo / d_load >= 1.0`, C^inf smooth
    # across all `f_eff in (0, 1]` and `W >= 0`, anchored identically at `A_b(W0) == rho * f_eff` with ZERO step threshold!).
    tau_turn = max(1.0, float(apo_ago2_turnover_ratio))

    def _compute_continuous_total_loaded_scale(tau_val: float) -> tuple[float, float]:
        t_v = max(1.0, float(tau_val))
        den_c0 = t_v * max(1e-6, 1.0 - f_eff)
        num_sc = f_eff + den_c0
        den_sc = max(1e-18, den_c0 * ref_w_sum + f_eff * cur_w_sum)
        return num_sc, den_sc

    num_turn_eff, denom_turn_eff = _compute_continuous_total_loaded_scale(tau_turn)
    num_fixed_ref, denom_fixed_ref = _compute_continuous_total_loaded_scale(1.0)
    num_inter_ref, denom_inter_ref = _compute_continuous_total_loaded_scale(2.0)
    num_rapid_ref, denom_rapid_ref = _compute_continuous_total_loaded_scale(4.0)
    unmeasured_total_ago2_sensitivity = (
        {
            "apoAgo2TurnoverRatioApplied": round(tau_turn, 4),
            "fixedTotalAgo2PoolLoadedPerMrna": round((rho * f_eff) * (num_fixed_ref * cur_w_sum) / denom_fixed_ref, 8),
            "intermediateApoTurnoverLoadedPerMrna": round((rho * f_eff) * (num_inter_ref * cur_w_sum) / denom_inter_ref, 8),
            "appliedTurnoverModelLoadedPerMrna": round((rho * f_eff) * (num_turn_eff * cur_w_sum) / denom_turn_eff, 8),
            "rapidApoTurnoverLoadedPerMrna": round((rho * f_eff) * (num_rapid_ref * cur_w_sum) / denom_rapid_ref, 8),
        }
        if (fixed_loaded_risc_by_mirna is None and use_loading_comp and abs(cur_w_sum - ref_w_sum) > 1e-12 * max(1.0, ref_w_sum))
        else None
    )

    site_bundle = _ec._get_db_binding_site_bundle(conn)
    if utr_isoform_profiles is not None and site_bundle.get("has_sites"):
        needs_auto_seq_verify = any(
            str(e_u.get("sequence") or "") and not isinstance(e_u.get("verifiedPhysicalDbSitesByOwner"), dict)
            for p_list_u in utr_isoform_profiles.values()
            for e_u in p_list_u
        )
        if needs_auto_seq_verify:
            utr_isoform_profiles = {
                gk_u: [dict(e_u) for e_u in p_list_u]
                for gk_u, p_list_u in utr_isoform_profiles.items()
            }
            synth_meta_u = {
                gk_u: {"classObjects": [dict(e_u, classIndex=i_u) for i_u, e_u in enumerate(p_list_u)]}
                for gk_u, p_list_u in utr_isoform_profiles.items()
                if any(str(e_u.get("sequence") or "") for e_u in p_list_u)
            }
            _ec._annotate_verified_db_sites_on_utr_profiles(
                conn,
                site_bundle,
                utr_isoform_profiles,
                synth_meta_u,
            )
    has_prov = _ec._target_prediction_has_provenance(conn)
    prov_col = ", representative_transcript_id, site_type_summary, utr_span, mean_isoform_ratio" if has_prov else ""

    continuous_active_by_mirna: dict[str, float] = {}
    # `(m_name, w_val, f_loaded, f_accessible, f_sequestered, fams, extra_m)`
    per_guide_specs: list[tuple[str, float, float, float, float, tuple[str, ...], list[tuple[Any, ...]]]] = []
    all_db_fams_needed: set[str] = set()
    no_target_mirnas: set[str] = set()
    total_loaded_risc_frac = 0.0
    total_sequestered_risc_frac = 0.0
    guide_loaded_map: dict[str, tuple[float, float, float]] = {}

    mirna_fams_preload = _ec.get_mirna_to_families_map(conn, site_bundle.get("dbContentHash"))
    # Detect ZSWIM8-mediated TDMD trigger demand from curated endogenous human triggers + custom sequence UTRs (`B-05`)
    tdmd_susceptible_sites_found: list[dict[str, Any]] = []
    tdmd_demand_by_guide: dict[str, float] = {}
    for trig_gene, trig_specs in _ec.HUMAN_ENDOGENOUS_TDMD_TRIGGERS.items():
        gi_tr = g2i.get(trig_gene)
        if gi_tr is not None and m_conc_list[gi_tr] > 0.0:
            m_tr = m_conc_list[gi_tr]
            for ts_rec in trig_specs:
                m_tgt = str(ts_rec["mirna"])
                if float(mirna_weights.get(m_tgt, 0.0)) > 0.0:
                    k_cat_tr = float(ts_rec.get("k_cat", 10.0))
                    tdmd_demand_by_guide[m_tgt] = tdmd_demand_by_guide.get(m_tgt, 0.0) + m_tr * (k_cat_tr / 10.0)
                    tdmd_susceptible_sites_found.append(
                        {
                            "mirna": m_tgt,
                            "gene": trig_gene,
                            "transcriptId": "curated_endogenous_tdmd_trigger",
                            "utrStart": 0,
                            "utrEnd": 0,
                            "siteType": "endogenous_zswim8_trigger",
                            "source": str(ts_rec.get("source", "")),
                        }
                    )
    all_mirna_seqs = _ec.get_cached_mirna_sequences_by_canonical(conn, site_bundle.get("dbContentHash"))
    seq_by_m_all: dict[str, str] = {
        m_k: all_mirna_seqs[m_k]
        for m_k, w_k in mirna_weights.items()
        if float(w_k) > 0.0 and m_k in all_mirna_seqs
    }
    if utr_isoform_profiles is not None:
        expr_seq_genes = [
            gn_td
            for gn_td, plist_td in utr_isoform_profiles.items()
            if g2i.get(gn_td) is not None
            and m_conc_list[g2i[gn_td]] > 0.0
            and any(str(e_td.get("sequence") or "") for e_td in plist_td)
        ]
        if expr_seq_genes and seq_by_m_all:
            for m_td, g_seq_td in sorted(seq_by_m_all.items()):
                if len(g_seq_td) < 19:
                    continue
                for gn_td in expr_seq_genes:
                    gi_td = g2i[gn_td]
                    m_g_td = m_conc_list[gi_td]
                    for e_td in utr_isoform_profiles[gn_td]:
                        seq_td = str(e_td.get("sequence") or "")
                        sh_td = max(0.0, float(e_td.get("expressionShare") or 0.0))
                        if len(seq_td) < 18 or sh_td <= 0.0:
                            continue
                        for us_h, ue_h, st_h in _ec._scan_canonical_mirna_hits_in_utr(seq_td, g_seq_td, include_offset_6mer=False):
                            td_hit = _ec.detect_tdmd_susceptible_pairing(seq_td, g_seq_td, us_h, ue_h)
                            if td_hit is not None and td_hit.get("tdmdSusceptible"):
                                tdmd_demand_by_guide[m_td] = tdmd_demand_by_guide.get(m_td, 0.0) + m_g_td * sh_td
                                tdmd_susceptible_sites_found.append(
                                    {
                                        "mirna": m_td,
                                        "gene": gn_td,
                                        "transcriptId": str(e_td.get("transcriptId") or ""),
                                        "utrStart": us_h,
                                        "utrEnd": ue_h,
                                        "siteType": st_h,
                                        "threePrimeWcPairs": td_hit["threePrimeWcPairs"],
                                        "maxContiguousThreePrimeWc": td_hit["maxContiguousThreePrimeWc"],
                                    }
                                )
    # Baseline-anchored saturable ZSWIM8 TDMD clearance (`B-05`):
    # Step-1 measured small-RNA-seq (`is_baseline_state=True`) already observes post-TDMD steady-state counts (never double-attenuate!).
    # In State B (`is_baseline_state=False`), ZSWIM8 trigger clearance saturates with guide supply (`theta <= 1` trigger titration)
    # and adjusts `eff_tdmd_weights` BEFORE `denom_turn_eff` so cleared guide frees shared apo-AGO2 slots!
    tdmd_attenuated_guides: dict[str, float] = {}
    eff_tdmd_weights: dict[str, float] = {}
    for m_k, raw_w in mirna_weights.items():
        wv = max(0.0, float(raw_w))
        if (not is_baseline_state) and wv > 0.0 and m_k in tdmd_demand_by_guide and tdmd_demand_by_guide[m_k] > 0.0:
            d_trig = tdmd_demand_by_guide[m_k]
            w_share_approx = wv / max(1e-12, cur_w_sum)
            sat_factor = 1.0 / (1.0 + 8.0 * w_share_approx)
            tdmd_ret = 1.0 / (1.0 + 25.0 * d_trig * sat_factor)
            eff_tdmd_weights[m_k] = wv * tdmd_ret
            tdmd_attenuated_guides[m_k] = round(tdmd_ret, 6)
        else:
            eff_tdmd_weights[m_k] = wv
    if tdmd_attenuated_guides and use_loading_comp:
        cur_w_sum_eff = math.fsum(eff_tdmd_weights.values())
        den_c0_td = tau_turn * max(1e-6, 1.0 - f_eff)
        denom_turn_eff = max(1e-18, den_c0_td * ref_w_sum + f_eff * cur_w_sum_eff)
    for m_name, raw_w in sorted(eff_tdmd_weights.items()):
        w_val = max(0.0, float(raw_w))
        has_fixed_supply = fixed_loaded_risc_by_mirna is not None and m_name in fixed_loaded_risc_by_mirna
        if w_val <= 0.0 and not (has_fixed_supply and float(fixed_loaded_risc_by_mirna[m_name]) > 0.0):
            continue
        if has_fixed_supply:
            f_loaded = max(0.0, float(fixed_loaded_risc_by_mirna[m_name]))
        elif use_loading_comp:
            f_loaded = (rho * f_eff) * (num_turn_eff * w_val) / denom_turn_eff
        else:
            f_loaded = (rho * f_eff) * (w_val / max(1e-12, ref_w_sum))
        acc_frac = 1.0
        if target_accessible_fractions is not None and m_name in target_accessible_fractions:
            acc_frac = max(0.0, min(1.0, float(target_accessible_fractions[m_name])))
        f_acc = f_loaded * acc_frac
        f_seq = f_loaded - f_acc
        total_loaded_risc_frac += f_loaded
        total_sequestered_risc_frac += f_seq
        guide_loaded_map[m_name] = (f_loaded, f_acc, f_seq)
        continuous_active_by_mirna[m_name] = f_acc * float(max_mrna_molecules)
        is_masked_m = masked_target_mirnas is not None and m_name in masked_target_mirnas
        skip_db_m = eff_skip_db_mirnas is not None and m_name in eff_skip_db_mirnas
        fams = () if skip_db_m else mirna_fams_preload.get(m_name, ())
        if not skip_db_m:
            all_db_fams_needed.update(fams)
        extra_m = [] if is_masked_m else list((extra_sites_by_mirna or {}).get(m_name) or [])
        per_guide_specs.append((m_name, w_val, f_loaded, f_acc, f_seq, fams, extra_m))

    fallback_sites_by_fam: dict[str, list[tuple[str, str, int, int, str, float, float, float, float, float | None]]] = {}
    needed_fallback_fams = sorted(
        fk for fk in all_db_fams_needed if not site_bundle["has_sites"] or fk not in site_bundle["by_family"]
    )
    if needed_fallback_fams:
        placeholders = ",".join("?" for _ in needed_fallback_fams)
        pred_rows = conn.execute(
            f"""
            SELECT targetscan_family, gene_symbol, context_score, weighted_context_score, site_count{prov_col}
            FROM target_prediction
            WHERE targetscan_family IN ({placeholders})
            """,
            needed_fallback_fams,
        ).fetchall()
        for pr in pred_rows:
            fk = str(pr["targetscan_family"])
            gn = str(pr["gene_symbol"])
            tx = str(pr["representative_transcript_id"] or "") if has_prov else ""
            stype = str(pr["site_type_summary"] or "8mer") if has_prov else "8mer"
            def_air = float(pr["mean_isoform_ratio"] or 1.0) if has_prov and pr["mean_isoform_ratio"] is not None else 1.0
            def_air = max(0.0, min(1.0, def_air))
            wcs = float(pr["weighted_context_score"]) if pr["weighted_context_score"] is not None else 0.0
            unadj_cs = (
                float(pr["context_score"])
                if pr["context_score"] is not None
                else _ec.compute_unadjusted_cs_from_wcs_and_air(wcs, def_air)
            )
            scnt = max(1, int(pr["site_count"] or 1))
            per_site_cs = unadj_cs / float(scnt)
            ka_rel = math.exp(min(6.5, max(-3.0, -_ec._fallback_ln_kd_from_context_score(stype, per_site_cs))))
            for idx_fb in range(scnt):
                fallback_sites_by_fam.setdefault(fk, []).append(
                    (gn, tx, -(idx_fb + 1), 0, stype, per_site_cs, wcs / float(scnt), def_air, ka_rel, None)
                )

    # Resolve guide-specific site/affinity tables FIRST, then pool guides ONLY when their resolved binding parameters
    # across all expressed genes are 100% identical (preserving distinct guide K_D values within shared seed families!).
    pooled_groups_by_sig: dict[tuple[Any, ...], dict[str, Any]] = {}
    pooled_group_order: list[tuple[Any, ...]] = []
    per_guide_conservation: dict[str, dict[str, float]] = {}

    w_guide_spec = 0.0
    w_fam_fallback = 0.0
    w_pred_unexp = 0.0
    w_unindexed = 0.0
    cnt_guide_spec = 0
    cnt_fam_fallback = 0
    cnt_pred_unexp = 0
    cnt_unindexed = 0
    biochem_kd_site_entries = 0
    context_fallback_site_entries = 0
    unindexed_accessible_by_guide: dict[str, float] = {}

    _by_g_obj = site_bundle.get("by_guide")
    _by_f_obj = site_bundle.get("by_family")
    csr_gui_mask = (
        _by_g_obj.backing.build_expressed_gene_mask(g2i, m_conc_list)
        if (HAS_NUMPY and hasattr(_by_g_obj, "backing") and _by_g_obj.backing is not None)
        else None
    )
    csr_fam_mask = (
        _by_f_obj.backing.build_expressed_gene_mask(g2i, m_conc_list)
        if (HAS_NUMPY and hasattr(_by_f_obj, "backing") and _by_f_obj.backing is not None)
        else None
    )

    csr_gui_sim_idx = (
        _by_g_obj.backing.build_gene_sim_index_map(g2i, m_conc_list)
        if (HAS_NUMPY and hasattr(_by_g_obj, "backing") and _by_g_obj.backing is not None and hasattr(_by_g_obj.backing, "build_gene_sim_index_map"))
        else None
    )
    csr_fam_sim_idx = (
        _by_f_obj.backing.build_gene_sim_index_map(g2i, m_conc_list)
        if (HAS_NUMPY and hasattr(_by_f_obj, "backing") and _by_f_obj.backing is not None and hasattr(_by_f_obj.backing, "build_gene_sim_index_map"))
        else None
    )
    has_any_seq_backed_utr = bool(
        utr_isoform_profiles
        and any(
            isinstance(e_s.get("verifiedPhysicalDbSitesByOwner"), dict)
            for prof_sq in utr_isoform_profiles.values()
            for e_s in (prof_sq or ())
        )
    )
    _csr_guide_cache_map: dict[tuple[str, tuple[str, ...], bool], tuple[bool, dict[str, list[Any]], int, int, tuple[Any, ...]]] | None = None
    if (
        HAS_NUMPY
        and not has_any_seq_backed_utr
        and not masked_site_keys
        and not physical_site_affinity_overrides
        and site_bundle.get("storageBackend") == "csr_mmap_v1"
        and (csr_gui_sim_idx is not None or csr_fam_sim_idx is not None)
    ):
        _expr_genes_sig = hashlib.sha1(
            "\n".join(genes[gi_c] for gi_c, mc_c in enumerate(m_conc_list) if mc_c > 0.0).encode("utf-8")
        ).digest()
        _csr_tx_key = (str(site_bundle.get("dbContentHash") or ""), _expr_genes_sig, str(eff_overlap_mode))
        _csr_cache_root = globals().setdefault("_CSR_EXPRESSED_GUIDE_SITES_CACHE", {})
        _csr_guide_cache_map = _csr_cache_root.get(_csr_tx_key)
        if _csr_guide_cache_map is None:
            if len(_csr_cache_root) >= 6:
                _csr_cache_root.clear()
            _csr_guide_cache_map = {}
            _csr_cache_root[_csr_tx_key] = _csr_guide_cache_map

    for m_name, w_val, _f_loaded, f_m, _f_seq, fams_t, extra_slist in per_guide_specs:
        skip_db_m = eff_skip_db_mirnas is not None and m_name in eff_skip_db_mirnas
        has_guide_specific = (not skip_db_m) and bool(site_bundle.get("has_guide_sites") and m_name in site_bundle["by_guide"])
        is_masked_guide_m = masked_target_mirnas is not None and m_name in masked_target_mirnas

        # R-11: Fast family-fallback group pooling + zero-tuple CSR slice extraction when no sequence/site overrides apply
        if (
            not skip_db_m
            and not is_masked_guide_m
            and not has_guide_specific
            and not extra_slist
            and not has_any_seq_backed_utr
            and not masked_site_keys
            and not physical_site_affinity_overrides
            and eff_overlap_mode != "independent"
            and fams_t
            and ("db_fam_fallback", fams_t) in pooled_groups_by_sig
        ):
            prev_fgrp = pooled_groups_by_sig[("db_fam_fallback", fams_t)]
            if prev_fgrp["accepted_by_gene"]:
                w_fam_fallback += w_val
                cnt_fam_fallback += 1
                biochem_kd_site_entries += int(prev_fgrp.get("_grp_bkd_cnt", 0))
                context_fallback_site_entries += int(prev_fgrp.get("_grp_cfb_cnt", 0))
                prev_fgrp["members"].append((m_name, f_m))
                continue

        use_csr_zero_tuple = bool(
            HAS_NUMPY
            and not skip_db_m
            and not has_any_seq_backed_utr
            and not masked_site_keys
            and not physical_site_affinity_overrides
            and not extra_slist
            and site_bundle.get("storageBackend") == "csr_mmap_v1"
            and (csr_gui_sim_idx is not None or csr_fam_sim_idx is not None)
            and hasattr(_by_g_obj, "backing")
            and hasattr(_by_f_obj, "backing")
            and all((site_bundle.get("has_sites") and fk in _by_f_obj) for fk in fams_t)
        )
        if use_csr_zero_tuple:
            _csr_g_ckey = (m_name, fams_t, bool(has_guide_specific))
            _csr_g_hit = _csr_guide_cache_map.get(_csr_g_ckey) if _csr_guide_cache_map is not None else None
            if _csr_g_hit is not None:
                has_any_db_rows_z, accepted_by_gene_z, grp_bkd_z, grp_cfb_z, sig_kz = _csr_g_hit
                if not has_any_db_rows_z and not has_guide_specific:
                    no_target_mirnas.add(m_name)
                    w_unindexed += w_val
                    cnt_unindexed += 1
                    unindexed_accessible_by_guide[m_name] = f_m
                    sig_unidx_z2: tuple[Any, ...] = ("unindexed", m_name)
                    pooled_groups_by_sig[sig_unidx_z2] = {
                        "members": [(m_name, f_m)],
                        "fams": fams_t,
                        "has_any_spec": False,
                        "is_unindexed": not is_masked_guide_m,
                        "is_masked_guide": is_masked_guide_m,
                        "accepted_by_gene": {},
                    }
                    pooled_group_order.append(sig_unidx_z2)
                    continue
                biochem_kd_site_entries += grp_bkd_z
                context_fallback_site_entries += grp_cfb_z
                if not accepted_by_gene_z:
                    w_pred_unexp += w_val
                    cnt_pred_unexp += 1
                else:
                    if has_guide_specific:
                        w_guide_spec += w_val
                        cnt_guide_spec += 1
                    else:
                        w_fam_fallback += w_val
                        cnt_fam_fallback += 1
                if sig_kz not in pooled_groups_by_sig:
                    pooled_groups_by_sig[sig_kz] = {
                        "members": [],
                        "fams": fams_t,
                        "has_any_spec": True,
                        "is_unindexed": False,
                        "accepted_by_gene": accepted_by_gene_z,
                        "_grp_bkd_cnt": grp_bkd_z,
                        "_grp_cfb_cnt": grp_cfb_z,
                    }
                    pooled_group_order.append(sig_kz)
                pooled_groups_by_sig[sig_kz]["members"].append((m_name, f_m))
                continue
            # Ensure supplementary index cache is populated once per (db, guide, fams) if guide-specific
            gui_b_z = _by_g_obj.backing
            fam_b_z = _by_f_obj.backing
            csr_slices_z: list[dict[str, Any]] = []
            has_any_db_rows_z = False
            if has_guide_specific and gui_b_z is not None:
                gb_z = _by_g_obj.get_owner_bounds(m_name)
                if gb_z is not None:
                    lo_gz, hi_gz = gb_z
                    if hi_gz > lo_gz:
                        has_any_db_rows_z = True
                    ck_sz = (str(site_bundle.get("dbContentHash") or ""), m_name, tuple(fams_t))
                    with _ec._CSR_GUIDE_SUPP_IDX_LOCK:
                        has_supp_cached = ck_sz in _ec._CSR_GUIDE_SUPP_IDX_CACHE
                    if not has_supp_cached and fam_b_z is not None:
                        _ec._resolve_canonical_guide_db_site_records(
                            site_bundle, m_name, fams_t, fallback_sites_by_fam=fallback_sites_by_fam, csr_gui_mask=csr_gui_mask, csr_fam_mask=csr_fam_mask
                        )
                    sl_gz = gui_b_z.extract_expressed_slice_arrays(lo_gz, hi_gz, csr_gui_sim_idx)
                    if sl_gz is not None and sl_gz["size"] > 0:
                        csr_slices_z.append(sl_gz)
                    with _ec._CSR_GUIDE_SUPP_IDX_LOCK:
                        supp_z = _ec._CSR_GUIDE_SUPP_IDX_CACHE.get(ck_sz)
                    if fam_b_z is not None and supp_z is not None and len(supp_z) > 0:
                        has_any_db_rows_z = True
                        sl_fz = fam_b_z.extract_expressed_index_arrays(supp_z, csr_fam_sim_idx)
                        if sl_fz is not None and sl_fz["size"] > 0:
                            csr_slices_z.append(sl_fz)
            elif fam_b_z is not None:
                st_3p_z = (
                    {sid for sid, st_s in enumerate(fam_b_z.stypes) if _ec._is_guide_specific_3prime_compensatory_site(st_s)}
                    if site_bundle.get("has_guide_sites")
                    else set()
                )
                for fk_z in fams_t:
                    fb_z = _by_f_obj.get_owner_bounds(fk_z)
                    if fb_z is None:
                        continue
                    lo_fz, hi_fz = fb_z
                    if hi_fz <= lo_fz:
                        continue
                    has_any_db_rows_z = True
                    sl_fz = fam_b_z.extract_expressed_slice_arrays(lo_fz, hi_fz, csr_fam_sim_idx)
                    if sl_fz is not None and sl_fz["size"] > 0:
                        if st_3p_z:
                            keep_st = np.fromiter((int(s_id) not in st_3p_z for s_id in sl_fz["stype_id"].tolist()), dtype=bool, count=sl_fz["size"])
                            if not bool(np.all(keep_st)):
                                sl_fz = {
                                    **sl_fz,
                                    "size": int(np.count_nonzero(keep_st)),
                                    "sim_gi": sl_fz["sim_gi"][keep_st],
                                    "csr_gid": sl_fz["csr_gid"][keep_st],
                                    "tx_id": sl_fz["tx_id"][keep_st],
                                    "us": sl_fz["us"][keep_st],
                                    "ue": sl_fz["ue"][keep_st],
                                    "stype_id": sl_fz["stype_id"][keep_st],
                                    "floats": sl_fz["floats"][keep_st],
                                }
                        if sl_fz["size"] > 0:
                            csr_slices_z.append(sl_fz)

            if not has_any_db_rows_z and not has_guide_specific:
                if _csr_guide_cache_map is not None:
                    _csr_guide_cache_map[_csr_g_ckey] = (False, {}, 0, 0, ("unindexed", m_name))
                no_target_mirnas.add(m_name)
                w_unindexed += w_val
                cnt_unindexed += 1
                unindexed_accessible_by_guide[m_name] = f_m
                sig_unidx_z: tuple[Any, ...] = ("unindexed", m_name)
                pooled_groups_by_sig[sig_unidx_z] = {
                    "members": [(m_name, f_m)],
                    "fams": fams_t,
                    "has_any_spec": False,
                    "is_unindexed": not is_masked_guide_m,
                    "is_masked_guide": is_masked_guide_m,
                    "accepted_by_gene": {},
                }
                pooled_group_order.append(sig_unidx_z)
                continue

            accepted_by_gene_z: dict[str, list[Any]] = {}
            seen_coords_z: dict[tuple[str, str, int, int], int] = {}
            grp_bkd_z = 0
            grp_cfb_z = 0
            isnan_z = math.isnan
            for sl_z in csr_slices_z:
                gv_z = sl_z["genes_vocab"]
                tv_z = sl_z["txs_vocab"]
                sv_z = sl_z["stypes_vocab"]
                gids_z = sl_z["csr_gid"].tolist()
                tids_z = sl_z["tx_id"].tolist()
                uss_z = sl_z["us"].tolist()
                ues_z = sl_z["ue"].tolist()
                sids_z = sl_z["stype_id"].tolist()
                fls_z = sl_z["floats"].tolist()
                for kz in range(sl_z["size"]):
                    gn_z = gv_z[gids_z[kz]]
                    tx_z = tv_z[tids_z[kz]]
                    us_z = uss_z[kz]
                    ue_z = ues_z[kz]
                    st_z = sv_z[sids_z[kz]]
                    fl_row = fls_z[kz]
                    ucs_z = fl_row[0]
                    air_z = fl_row[2]
                    ka_z = fl_row[3]
                    rk_z = fl_row[4]
                    has_bkd_z = not isnan_z(rk_z)
                    lkd_z = None if not has_bkd_z else rk_z
                    tx_key_z = tx_z if tx_z else ""
                    ck_z = (gn_z, tx_key_z, us_z, ue_z)
                    gl_z = accepted_by_gene_z.setdefault(gn_z, [])
                    if ck_z in seen_coords_z:
                        p_ex = seen_coords_z[ck_z]
                        if ka_z > gl_z[p_ex][7]:
                            if gl_z[p_ex][8] != has_bkd_z:
                                if has_bkd_z:
                                    grp_bkd_z += 1
                                    grp_cfb_z = max(0, grp_cfb_z - 1)
                                else:
                                    grp_cfb_z += 1
                                    grp_bkd_z = max(0, grp_bkd_z - 1)
                            gl_z[p_ex] = (gn_z, tx_z, us_z, ue_z, st_z, ucs_z, air_z, ka_z, has_bkd_z, lkd_z)
                    else:
                        seen_coords_z[ck_z] = len(gl_z)
                        gl_z.append((gn_z, tx_z, us_z, ue_z, st_z, ucs_z, air_z, ka_z, has_bkd_z, lkd_z))
                        if has_bkd_z:
                            grp_bkd_z += 1
                        else:
                            grp_cfb_z += 1

            biochem_kd_site_entries += grp_bkd_z
            context_fallback_site_entries += grp_cfb_z
            if not accepted_by_gene_z:
                w_pred_unexp += w_val
                cnt_pred_unexp += 1
                sig_kz: tuple[Any, ...] = ("empty_expressed", m_name)
            else:
                if has_guide_specific:
                    w_guide_spec += w_val
                    cnt_guide_spec += 1
                else:
                    w_fam_fallback += w_val
                    cnt_fam_fallback += 1
                if eff_overlap_mode == "independent":
                    sig_kz = ("independent_guide", m_name)
                elif not has_guide_specific and fams_t:
                    sig_kz = ("db_fam_fallback", fams_t)
                else:
                    sig_kz = (
                        "identical_sites",
                        tuple(
                            (
                                gn_s,
                                tx_s.split(".", 1)[0] if tx_s else "",
                                us_s,
                                ue_s,
                                st_s,
                                round(ucs_s, 6),
                                round(air_s, 6),
                                round(ka_s, 9),
                                bkd_s,
                            )
                            for gn_s in sorted(accepted_by_gene_z)
                            for (_g_s, tx_s, us_s, ue_s, st_s, ucs_s, air_s, ka_s, bkd_s, _lk_s) in accepted_by_gene_z[gn_s]
                        ),
                    )
            if _csr_guide_cache_map is not None:
                _csr_guide_cache_map[_csr_g_ckey] = (has_any_db_rows_z, accepted_by_gene_z, grp_bkd_z, grp_cfb_z, sig_kz)
            if sig_kz not in pooled_groups_by_sig:
                pooled_groups_by_sig[sig_kz] = {
                    "members": [],
                    "fams": fams_t,
                    "has_any_spec": True,
                    "is_unindexed": False,
                    "accepted_by_gene": accepted_by_gene_z,
                    "_grp_bkd_cnt": grp_bkd_z,
                    "_grp_cfb_cnt": grp_cfb_z,
                }
                pooled_group_order.append(sig_kz)
            pooled_groups_by_sig[sig_kz]["members"].append((m_name, f_m))
            continue

        src_lists = (
            []
            if skip_db_m
            else _ec._resolve_canonical_guide_db_site_records(
                site_bundle,
                m_name,
                fams_t,
                fallback_sites_by_fam=fallback_sites_by_fam,
                csr_gui_mask=csr_gui_mask,
                csr_fam_mask=csr_fam_mask,
            )
        )
        has_fam_db = bool(src_lists)
        is_masked_guide_m = masked_target_mirnas is not None and m_name in masked_target_mirnas
        if not has_guide_specific and not has_fam_db and not extra_slist:
            no_target_mirnas.add(m_name)
            w_unindexed += w_val
            cnt_unindexed += 1
            unindexed_accessible_by_guide[m_name] = f_m
            sig_unidx: tuple[Any, ...] = ("unindexed", m_name)
            pooled_groups_by_sig[sig_unidx] = {
                "members": [(m_name, f_m)],
                "fams": fams_t,
                "has_any_spec": False,
                "is_unindexed": not is_masked_guide_m,
                "is_masked_guide": is_masked_guide_m,
                "accepted_by_gene": {},
            }
            pooled_group_order.append(sig_unidx)
            continue

        accepted_by_gene: dict[str, list[tuple[str, str, int, int, str, float, float, float, bool]]] = {}
        seen_db_coords: dict[tuple[Any, ...], int] = {}
        seq_backed_genes_handled: set[str] = set()
        if not skip_db_m and utr_isoform_profiles is not None:
            fam_owner_tags_m = tuple(f"fam:{fk}" for fk in fams_t)
            for gn_sq, prof_sq in sorted(utr_isoform_profiles.items()):
                gi_sq = g2i.get(gn_sq)
                if gi_sq is None or m_conc_list[gi_sq] <= 0.0:
                    continue
                seq_entries_sq = [e_s for e_s in prof_sq if isinstance(e_s.get("verifiedPhysicalDbSitesByOwner"), dict)]
                if not seq_entries_sq:
                    continue
                # If all entries in `prof_sq` are sequence-backed, DB sites on `gn_sq` are strictly canonicalized per sequence class!
                if len(seq_entries_sq) == len(prof_sq):
                    seq_backed_genes_handled.add(gn_sq)
                for e_s in seq_entries_sq:
                    tx_cls_s = str(e_s.get("transcriptId") or "")
                    tx_cls_b = tx_cls_s.split(".", 1)[0].strip()
                    seq_sha_e = str(e_s.get("utrSequenceSha256") or "").strip().lower()
                    tx_aliases_e: list[str] = []
                    if seq_sha_e:
                        tx_aliases_e.append(f"seqsha256:{seq_sha_e[:16]}")
                        tx_aliases_e.append(f"sha256:{seq_sha_e}")
                    for st_id in (e_s.get("sourceTranscriptIds") or ()):
                        if str(st_id).strip():
                            tx_aliases_e.append(str(st_id).strip())
                    unamb_bases_e = (
                        e_s["unambiguousSourceTranscriptBases"]
                        if "unambiguousSourceTranscriptBases" in e_s
                        else (e_s.get("sourceTranscriptBases") or ())
                    )
                    for sb_id in (unamb_bases_e or ()):
                        if str(sb_id).strip():
                            tx_aliases_e.append(str(sb_id).strip())
                    phys_by_ow = e_s.get("verifiedPhysicalDbSitesByOwner") or {}
                    guide_tag_m = f"guide:{m_name}"
                    guide_seq_coords = (
                        {(int(pr_g["utrStart"]), int(pr_g["utrEnd"])) for pr_g in phys_by_ow.get(guide_tag_m, ())}
                        if has_guide_specific
                        else set()
                    )
                    eff_owner_recs_m: list[tuple[str, dict[str, Any]]] = []
                    if has_guide_specific:
                        for pr_g in phys_by_ow.get(guide_tag_m, ()):
                            eff_owner_recs_m.append((guide_tag_m, pr_g))
                        for ft_m in fam_owner_tags_m:
                            for pr_f in phys_by_ow.get(ft_m, ()):
                                if _ec._is_guide_specific_3prime_compensatory_site(str(pr_f.get("siteType") or "")):
                                    continue
                                if (int(pr_f["utrStart"]), int(pr_f["utrEnd"])) not in guide_seq_coords:
                                    eff_owner_recs_m.append((ft_m, pr_f))
                    else:
                        for ft_m in fam_owner_tags_m:
                            for pr_f in phys_by_ow.get(ft_m, ()):
                                if site_bundle.get("has_guide_sites") and _ec._is_guide_specific_3prime_compensatory_site(
                                    str(pr_f.get("siteType") or "")
                                ):
                                    continue
                                eff_owner_recs_m.append((ft_m, pr_f))
                    for ot_m, p_rec in eff_owner_recs_m:
                        p_us = int(p_rec["utrStart"])
                        p_ue = int(p_rec["utrEnd"])
                        p_st = str(p_rec["siteType"])
                        if _ec._is_site_masked(
                            masked_site_keys,
                            m_name,
                            gn_sq,
                            p_us,
                            p_ue,
                            tx_cls=tx_cls_s or tx_cls_b,
                            tx_aliases=tx_aliases_e,
                        ):
                            continue
                        ov_site_val: tuple[float, float | None] | None = _ec._lookup_site_affinity_override(
                            physical_site_affinity_overrides,
                            gn_sq,
                            tx_cls_s or tx_cls_b,
                            ot_m,
                            m_name,
                            p_us,
                            p_ue,
                            tx_aliases=tx_aliases_e,
                        )
                        if ov_site_val is not None:
                            p_ka = float(ov_site_val[0])
                            p_ucs = float(ov_site_val[1]) if ov_site_val[1] is not None else float(p_rec["adoptedContextScore"])
                        elif physical_site_affinity_bound_mode == "min_affinity":
                            p_ucs = float(p_rec.get("maxContextScore", p_rec["adoptedContextScore"]))
                            p_ka = float(p_rec.get("minKaRel", p_rec["adoptedKaRel"]))
                        elif physical_site_affinity_bound_mode == "max_affinity":
                            p_ucs = float(p_rec.get("minContextScore", p_rec["adoptedContextScore"]))
                            p_ka = float(p_rec.get("maxKaRel", p_rec["adoptedKaRel"]))
                        else:
                            p_ucs = float(p_rec["adoptedContextScore"])
                            p_ka = float(p_rec["adoptedKaRel"])
                        p_air = float(p_rec["adoptedDefaultAir"])
                        p_bkd = bool(p_rec["hasBiochemKd"])
                        p_ln_kd: float | None = (-math.log(max(1e-12, p_ka))) if p_bkd else None
                        ck_p = ("phys_seq", gn_sq, tx_cls_b, p_us, p_ue, p_st)
                        g_list = accepted_by_gene.setdefault(gn_sq, [])
                        if ck_p in seen_db_coords:
                            pos_ex = seen_db_coords[ck_p]
                            if p_ka > g_list[pos_ex][7]:
                                prev_bkd = g_list[pos_ex][8]
                                if prev_bkd != p_bkd:
                                    if p_bkd:
                                        biochem_kd_site_entries += 1
                                        context_fallback_site_entries = max(0, context_fallback_site_entries - 1)
                                    else:
                                        context_fallback_site_entries += 1
                                        biochem_kd_site_entries = max(0, biochem_kd_site_entries - 1)
                                g_list[pos_ex] = (gn_sq, tx_cls_s, p_us, p_ue, p_st, p_ucs, p_air, p_ka, p_bkd, p_ln_kd)
                        else:
                            seen_db_coords[ck_p] = len(g_list)
                            g_list.append((gn_sq, tx_cls_s, p_us, p_ue, p_st, p_ucs, p_air, p_ka, p_bkd, p_ln_kd))
                            if p_bkd:
                                biochem_kd_site_entries += 1
                            else:
                                context_fallback_site_entries += 1

        for src_list in src_lists:
            for gn, tx, us, ue, stype, unadj_cs, _wcs_db, def_air, ka_rel, _ln_kd in src_list:
                if gn in seq_backed_genes_handled:
                    continue
                gi = g2i.get(gn)
                if gi is None or m_conc_list[gi] <= 0.0:
                    continue
                tx_full_db = str(tx or "").strip()
                tx_base = tx_full_db.split(".", 1)[0] if tx_full_db else ""
                if _ec._is_site_masked(
                    masked_site_keys,
                    m_name,
                    gn,
                    int(us),
                    int(ue),
                    tx_cls=tx_full_db or tx_base,
                    tx_aliases=[tx_base] if tx_base and tx_base != tx_full_db else None,
                ):
                    continue
                if physical_site_affinity_overrides:
                    ov_db_val = _ec._lookup_site_affinity_override(
                        physical_site_affinity_overrides,
                        gn,
                        tx_full_db or tx_base,
                        f"guide:{m_name}",
                        m_name,
                        int(us),
                        int(ue),
                        tx_aliases=[tx_base] if tx_base and tx_base != tx_full_db else None,
                    )
                    if ov_db_val is not None:
                        ka_rel = float(ov_db_val[0])
                        if ov_db_val[1] is not None:
                            unadj_cs = float(ov_db_val[1])
                ck = (gn, tx_full_db or tx_base, us, ue)
                g_list = accepted_by_gene.setdefault(gn, [])
                has_bkd = _ln_kd is not None
                if ck in seen_db_coords:
                    pos_existing = seen_db_coords[ck]
                    if ka_rel > g_list[pos_existing][7]:
                        prev_bkd = g_list[pos_existing][8]
                        if prev_bkd != has_bkd:
                            if has_bkd:
                                biochem_kd_site_entries += 1
                                context_fallback_site_entries = max(0, context_fallback_site_entries - 1)
                            else:
                                context_fallback_site_entries += 1
                                biochem_kd_site_entries = max(0, biochem_kd_site_entries - 1)
                        g_list[pos_existing] = (gn, tx, us, ue, stype, unadj_cs, def_air, ka_rel, has_bkd, _ln_kd)
                else:
                    seen_db_coords[ck] = len(g_list)
                    g_list.append((gn, tx, us, ue, stype, unadj_cs, def_air, ka_rel, has_bkd, _ln_kd))
                    if has_bkd:
                        biochem_kd_site_entries += 1
                    else:
                        context_fallback_site_entries += 1

        for extra_tup in extra_slist:
            gn, tx_e, us_e, ue_e, stype_e, ucs_e, dair_e, ka_e = extra_tup[:8]
            override_exact = bool(extra_tup[8]) if len(extra_tup) >= 9 else False
            gi = g2i.get(gn)
            if gi is None or m_conc_list[gi] <= 0.0:
                continue
            tx_e_full = str(tx_e or "").strip()
            tx_e_base = tx_e_full.split(".", 1)[0] if tx_e_full else ""
            ext_tx_aliases: list[str] = [tx_e_base] if tx_e_base and tx_e_base != tx_e_full else []
            if utr_isoform_profiles and gn in utr_isoform_profiles:
                for pe_x in utr_isoform_profiles[gn]:
                    if str(pe_x.get("transcriptId") or "") in {tx_e_full, tx_e_base}:
                        sh_x = str(pe_x.get("utrSequenceSha256") or "").strip().lower()
                        if sh_x:
                            ext_tx_aliases.append(f"seqsha256:{sh_x[:16]}")
                            ext_tx_aliases.append(f"sha256:{sh_x}")
                        ext_tx_aliases.extend(str(s_i) for s_i in (pe_x.get("sourceTranscriptIds") or ()) if str(s_i))
                        unamb_pe_x = (
                            pe_x["unambiguousSourceTranscriptBases"]
                            if "unambiguousSourceTranscriptBases" in pe_x
                            else (pe_x.get("sourceTranscriptBases") or ())
                        )
                        ext_tx_aliases.extend(str(s_b) for s_b in (unamb_pe_x or ()) if str(s_b))
            if _ec._is_site_masked(
                masked_site_keys,
                m_name,
                gn,
                int(us_e),
                int(ue_e),
                tx_cls=tx_e_full or tx_e_base,
                tx_aliases=ext_tx_aliases,
            ):
                continue
            g_list = accepted_by_gene.setdefault(gn, [])
            if physical_site_affinity_overrides and int(ue_e) > 0:
                ov_ext_val = _ec._lookup_site_affinity_override(
                    physical_site_affinity_overrides,
                    gn,
                    tx_e_full or tx_e_base,
                    f"guide:{m_name}",
                    m_name,
                    int(us_e),
                    int(ue_e),
                    tx_aliases=ext_tx_aliases,
                )
                if ov_ext_val is not None:
                    ka_e = float(ov_ext_val[0])
                    if ov_ext_val[1] is not None:
                        ucs_e = float(ov_ext_val[1])
                    override_exact = True
            duplicate_existing = False
            if us_e <= 0 and ue_e <= 0 and g_list:
                duplicate_existing = True
                if override_exact and len(g_list) == 1:
                    _g0, tx_0, us_0, ue_0, _st0, _ucs0, d_0, _ka0, _bk0, _lkd0 = g_list[0]
                    g_list[0] = (gn, tx_e or tx_0, us_0, ue_0, stype_e, ucs_e, d_0, ka_e, False, None)
            elif ue_e > 0:
                s_e_norm = min(max(1, us_e), ue_e)
                for idx_0, (_g0, tx_0, us_0, ue_0, _st0, _ucs0, d_0, _ka0, _bk0, _lkd0) in enumerate(g_list):
                    tx_0_base = tx_0.split(".", 1)[0] if tx_0 else ""
                    tx_compat = (not tx_e_base) or (not tx_0_base) or (tx_e_base == tx_0_base)
                    if tx_compat and ue_0 > 0:
                        s_0_norm = min(max(1, us_0), ue_0)
                        if s_e_norm == s_0_norm and ue_e == ue_0:
                            duplicate_existing = True
                            if override_exact:
                                g_list[idx_0] = (gn, tx_0 or tx_e, us_0, ue_0, stype_e, ucs_e, d_0, ka_e, False, None)
                            break
            if not duplicate_existing:
                g_list.append((gn, tx_e, us_e, ue_e, stype_e, ucs_e, dair_e, ka_e, False, None))

        if not accepted_by_gene:
            w_pred_unexp += w_val
            cnt_pred_unexp += 1
            sig_key: tuple[Any, ...] = ("empty_expressed", m_name)
        else:
            if has_guide_specific or skip_db_m:
                w_guide_spec += w_val
                cnt_guide_spec += 1
            else:
                w_fam_fallback += w_val
                cnt_fam_fallback += 1
            if eff_overlap_mode == "independent":
                # Never pool distinct guides under `siteOverlapMode='independent'` (true zero local site competition!)
                sig_key = ("independent_guide", m_name)
            else:
                sig_key = (
                    "identical_sites",
                    tuple(
                        (
                            gn,
                            tx.split(".", 1)[0] if tx else "",
                            us,
                            ue,
                            stype,
                            round(unadj_cs, 6),
                            round(def_air, 6),
                            round(ka_rel, 9),
                            has_bkd,
                        )
                        for gn in sorted(accepted_by_gene)
                        for (_g, tx, us, ue, stype, unadj_cs, def_air, ka_rel, has_bkd, _lkd_sig) in accepted_by_gene[gn]
                    ),
                )
        if sig_key not in pooled_groups_by_sig:
            pooled_groups_by_sig[sig_key] = {
                "members": [],
                "fams": fams_t,
                "has_any_spec": True,
                "is_unindexed": False,
                "accepted_by_gene": accepted_by_gene,
            }
            pooled_group_order.append(sig_key)
        pooled_groups_by_sig[sig_key]["members"].append((m_name, f_m))

    sub200_cnt = 0
    sub200_raw_pct: float | None = None
    sub200_cal_pct: float | None = None
    if raw_mirna_weights is not None:
        tot_raw_pos = math.fsum(max(0.0, float(v)) for v in raw_mirna_weights.values() if float(v) > 0.0)
        if tot_raw_pos > 0.0:
            sub200_raw_sum = 0.0
            sub200_cal_sum = 0.0
            for m_k, raw_v in raw_mirna_weights.items():
                rv = max(0.0, float(raw_v))
                if rv <= 0.0:
                    continue
                cpm_v = (rv / tot_raw_pos) * 1_000_000.0
                if cpm_v < 200.0:
                    sub200_cnt += 1
                    sub200_raw_sum += rv
                    sub200_cal_sum += max(0.0, float(mirna_weights.get(m_k, 0.0)))
            sub200_raw_pct = round(100.0 * sub200_raw_sum / tot_raw_pos, 4)
            sub200_cal_pct = round(100.0 * sub200_cal_sum / max(1e-12, cur_w_sum), 4)

    gs_pct = round(100.0 * w_guide_spec / cur_w_sum, 4)
    ff_pct = round(100.0 * w_fam_fallback / cur_w_sum, 4)
    pu_pct = round(100.0 * w_pred_unexp / cur_w_sum, 4)
    un_pct = round(100.0 * w_unindexed / cur_w_sum, 4)
    ago2_pool_coverage_summary = {
        "guideSpecificCoveredGuides": cnt_guide_spec,
        "familyFallbackCoveredGuides": cnt_fam_fallback,
        "predictedTargetsUnexpressedGuides": cnt_pred_unexp,
        "unindexedNoSiteGuides": cnt_unindexed,
        "guideSpecificCoveredWeightPct": gs_pct,
        "familyFallbackCoveredWeightPct": ff_pct,
        "predictedTargetsUnexpressedWeightPct": pu_pct,
        "unindexedNoSiteWeightPct": un_pct,
        "directGuideIndexedSharePct": gs_pct,
        "familyFallbackIndexedSharePct": ff_pct,
        "predictedTargetsUnexpressedSharePct": pu_pct,
        "unindexedNoSiteSharePct": un_pct,
        "sub200CpmGuideCount": sub200_cnt,
        "sub200CpmRawSharePct": sub200_raw_pct,
        "sub200CpmCalibratedWeightPct": sub200_cal_pct,
        "below200CpmRawSharePct": sub200_raw_pct,
        "below200CpmCalibratedSharePct": sub200_cal_pct,
    }

    rep_scale = float(repression_strength) / DEFAULT_REPRESSION_STRENGTH

    active_group_records: list[dict[str, Any]] = []
    total_free_unmatched_groups = 0.0
    total_bg_sink_bound_frac = 0.0
    active_physical_site_entries = 0
    adopted_kd_counts_by_gene: dict[str, list[int]] = {}
    transcript_sites_for_overlap: dict[tuple[int, str], list[tuple[int, int, int, int]]] = {}

    # Compute expression & APA-weighted effective 3'UTR length once per simulation for S1 non-conserved seed sponge (`Ext-7`)
    expressed_mean_3utr_len_sp: float | None = None
    _sc_atlas_sp = _ec.get_biophysical_sidecar_atlas()
    if float(nonconserved_seed_sponge_fraction) > 0.0:
        _utr_w_sum = 0.0
        _utr_m_sum = 0.0
        for _gi_u, _mc_u in enumerate(m_conc_list):
            if _mc_u <= 0.0:
                continue
            _gn_u = genes[_gi_u]
            if utr_isoform_profiles and _gn_u in utr_isoform_profiles and utr_isoform_profiles[_gn_u]:
                _iso_l = math.fsum(
                    max(0.0, float(_ie.get("expressionShare", 0.0)))
                    * float(_ie.get("utrLengthNt") or len(str(_ie.get("sequence") or "")) or 1280.0)
                    for _ie in utr_isoform_profiles[_gn_u]
                )
                _eff_l = _iso_l if _iso_l > 50.0 else float(_sc_atlas_sp.gene_utr_length_nt.get(_gn_u.upper(), 1280))
            else:
                _eff_l = float(_sc_atlas_sp.gene_utr_length_nt.get(_gn_u.upper(), 1280))
            _utr_w_sum += _mc_u * min(8000.0, max(80.0, _eff_l))
            _utr_m_sum += _mc_u
        if _utr_m_sum > 0.0:
            expressed_mean_3utr_len_sp = _utr_w_sum / _utr_m_sum

    _tot_expr_mass_const = math.fsum(m_conc_list)
    _n_modeled_pos_const = sum(1 for mc_v in m_conc_list if mc_v > 0.0)

    for sig_key in pooled_group_order:
        grp = pooled_groups_by_sig[sig_key]
        m_entries = grp["members"]
        f_tot = math.fsum(fm for _m, fm in m_entries)
        fams_t = grp["fams"]
        accepted_by_gene = grp["accepted_by_gene"]
        fam_display = fams_t[0] if fams_t else m_entries[0][0]

        if f_tot <= 0.0:
            for m_n, _fm in m_entries:
                fl_0, fa_0, fs_0 = guide_loaded_map.get(m_n, (0.0, 0.0, 0.0))
                per_guide_conservation[m_n] = {
                    "loadedAgo2PerMrna": round(fl_0, 12),
                    "sequesteredAgo2PerMrna": round(fs_0, 12),
                    "accessibleAgo2PerMrna": round(fa_0, 12),
                    "freeAgo2PerMrna": 0.0,
                    "boundAgo2PerMrna": 0.0,
                    "freeAgo2ConcentrationPm": 0.0,
                }
            continue

        s_gi: list[int] = []
        s_air: list[float] = []
        s_ka: list[float] = []
        s_raw_eff: list[float] = []
        s_eff: list[float] = []
        s_meta: list[tuple[str, str, int, int, str, float]] = []
        s_has_kd: list[bool] = []
        rec_id = len(active_group_records)
        n_grp_guides = len(m_entries)
        owner_keys_grp = tuple([f"guide:{m_n}" for m_n, _fm in m_entries] + [f"fam:{fk}" for fk in fams_t])

        for gn in sorted(accepted_by_gene):
            gi = g2i[gn]
            has_explicit_gene_utr = utr_isoform_profiles is not None and gn in utr_isoform_profiles
            _gene_utr_len_loc: float | None = None
            _gene_single_seq_loc: str | None = None
            _gene_apa_prof_loc: tuple[tuple[float, float], ...] | None = None
            if has_explicit_gene_utr and utr_isoform_profiles[gn]:
                _g_isos = utr_isoform_profiles[gn]
                _gene_utr_len_loc = math.fsum(
                    max(0.0, float(_ie.get("expressionShare", 0.0)))
                    * float(_ie.get("utrLengthNt") or len(str(_ie.get("sequence") or "")) or 0.0)
                    for _ie in _g_isos
                ) or None
                if len(_g_isos) == 1 and str(_g_isos[0].get("sequence") or ""):
                    _gene_single_seq_loc = str(_g_isos[0]["sequence"])
                if len(_g_isos) >= 2:
                    _apa_pts = tuple(
                        (
                            float(_ie.get("utrLengthNt") or len(str(_ie.get("sequence") or "")) or 0.0),
                            max(0.0, float(_ie.get("expressionShare", 0.0))),
                        )
                        for _ie in _g_isos
                        if str(_ie.get("isoformType") or "tandem_apa").lower() == "tandem_apa"
                    )
                    if _apa_pts:
                        _gene_apa_prof_loc = _apa_pts
            elif _sc_atlas_sp is not None:
                _gene_utr_len_loc = float(_sc_atlas_sp.gene_utr_length_nt.get(gn.upper(), 1280))
            for _g, tx, us, ue, stype, unadj_cs, def_air, ka_rel, has_bkd, _ln_kd in accepted_by_gene[gn]:
                u_gs, _smode = _ec.resolve_site_availability_for_gene(
                    gn,
                    max(0, us),
                    ue,
                    def_air,
                    site_transcript_id=tx,
                    gene_isoform_ratios=gene_isoform_ratios,
                    utr_isoform_profiles=utr_isoform_profiles,
                    site_isoform_ratios=site_isoform_ratios,
                    site_owner_keys=owner_keys_grp,
                )
                if u_gs <= _ec.ACTIVE_SITE_AVAILABILITY_MIN or ka_rel <= 0.0:
                    continue
                s_pos = len(s_gi)
                s_gi.append(gi)
                s_air.append(u_gs)
                acc_mult_r = _ec.compute_local_accessibility_multiplier(
                    us,
                    utr_end_1based=ue,
                    local_utr_seq=_gene_single_seq_loc,
                    mre_rel_start=(max(0, us - 1) if _gene_single_seq_loc and us > 0 else None),
                    mre_rel_end=(ue if _gene_single_seq_loc and ue > 0 else None),
                    utr_length_nt=_gene_utr_len_loc,
                    gene_symbol=gn,
                    mode=local_accessibility_mode,
                )
                s_ka.append(CALIBRATED_FREE_AGO2_ACTIVITY_SCALE * ka_rel * acc_mult_r)
                raw_e = (
                    rep_scale * _ec.UNIFORM_CONSTANT_POST_BINDING_EFFICACY
                    if eff_post_binding_mode == "uniform_constant"
                    else (
                        _ec.compute_orthogonal_post_binding_efficacy(
                            unadj_cs,
                            stype,
                            rep_scale,
                            predicted_ln_kd=_ln_kd,
                            utr_length_nt=_gene_utr_len_loc,
                            utr_start_1based=us,
                            utr_end_1based=ue,
                            gene_symbol=gn,
                            s3_mode=(
                                "bivariate_utr_flat_v1_25_0"
                                if eff_post_binding_mode == "pure_context_orthogonal_v1_25_0"
                                else (
                                    "kd_only_v1_24"
                                    if eff_post_binding_mode == "pure_context_orthogonal_v1_24"
                                    else (
                                        "kd_orthogonal_physical_utr_decay_v1_25_1"
                                        if eff_post_binding_mode == "pure_context_orthogonal_v1_25_1"
                                        else (
                                            "boundary_distance_physical_decay_v1_25_2"
                                            if eff_post_binding_mode == "pure_context_orthogonal_v1_25_2"
                                            else (
                                                "pure_boundary_distance_apa_decay_v1_25_3"
                                                if eff_post_binding_mode == "pure_context_orthogonal_v1_25_3"
                                                else "closed_loop_boundary_apa_decay"
                                            )
                                        )
                                    )
                                )
                            ),
                            apa_cleavage_profile=(
                                _gene_apa_prof_loc
                                if eff_post_binding_mode in {"pure_context_orthogonal", "pure_context_orthogonal_v1_25_3"}
                                else None
                            ),
                        )
                        if eff_post_binding_mode
                        in {
                            "pure_context_orthogonal",
                            "pure_context_orthogonal_v1_25_3",
                            "pure_context_orthogonal_v1_25_2",
                            "pure_context_orthogonal_v1_25_1",
                            "pure_context_orthogonal_v1_25_0",
                            "pure_context_orthogonal_v1_24",
                        }
                        else rep_scale * (0.18 + 1.35 * max(0.0, -unadj_cs))
                    )
                )
                s_raw_eff.append(raw_e)
                s_eff.append(u_gs * raw_e)
                us_clean = min(max(1, us), ue) if ue > 0 else max(0, us)
                s_meta.append((gn, tx, us_clean, ue, stype, u_gs))
                s_has_kd.append(bool(has_bkd))
                kd_pair = adopted_kd_counts_by_gene.setdefault(gn, [0, 0])
                kd_pair[0 if has_bkd else 1] += n_grp_guides
                if eff_overlap_mode in {"competitive", "exact_coordinate_only"} and ue > 0:
                    tx_key = "" if has_explicit_gene_utr else (tx.split(".", 1)[0] if tx else "")
                    transcript_sites_for_overlap.setdefault((gi, tx_key), []).append((us_clean, ue, rec_id, s_pos))

        shared_bg_pool_active = (
            bg_sink_mode == "shared_competitive_pool"
            and bg_sink_cap > 0.0
            and use_target_dep
            and not bool(grp.get("is_masked_guide"))
        )
        if not s_gi and not shared_bg_pool_active:
            if grp["has_any_spec"]:
                for m_n, _fm in m_entries:
                    no_target_mirnas.add(m_n)
            for m_n, fm_i in m_entries:
                fl_i, fa_i, fs_i = guide_loaded_map.get(m_n, (fm_i, fm_i, 0.0))
                if grp.get("is_unindexed") and bg_sink_cap > 0.0 and use_target_dep and fm_i > 0.0:
                    # Exact quadratic solution to f_free + bg_sink_cap * (1.5 * f_free)/(1 + 1.5 * f_free) = fm_i
                    ka_bg = 1.5
                    b_q = 1.0 + ka_bg * (bg_sink_cap - fm_i)
                    disc_q = max(0.0, b_q * b_q + 4.0 * ka_bg * fm_i)
                    f_fr_u = (-b_q + math.sqrt(disc_q)) / (2.0 * ka_bg)
                    f_bnd_u = max(0.0, fm_i - f_fr_u)
                    total_free_unmatched_groups += f_fr_u
                    total_bg_sink_bound_frac += f_bnd_u
                    per_guide_conservation[m_n] = {
                        "loadedAgo2PerMrna": round(fl_i, 12),
                        "sequesteredAgo2PerMrna": round(fs_i, 12),
                        "accessibleAgo2PerMrna": round(fa_i, 12),
                        "freeAgo2PerMrna": round(f_fr_u, 12),
                        "boundAgo2PerMrna": round(f_bnd_u, 12),
                        "freeAgo2ConcentrationPm": round(_ec.estimate_free_ago2_concentration_pm(f_fr_u, tissue_code=tissue_code), 4),
                    }
                else:
                    total_free_unmatched_groups += fm_i
                    per_guide_conservation[m_n] = {
                        "loadedAgo2PerMrna": round(fl_i, 12),
                        "sequesteredAgo2PerMrna": round(fs_i, 12),
                        "accessibleAgo2PerMrna": round(fa_i, 12),
                        "freeAgo2PerMrna": round(fm_i, 12),
                        "boundAgo2PerMrna": 0.0,
                        "freeAgo2ConcentrationPm": round(_ec.estimate_free_ago2_concentration_pm(fm_i, tissue_code=tissue_code), 4),
                    }
            continue

        if not s_gi and grp["has_any_spec"]:
            for m_n, _fm in m_entries:
                no_target_mirnas.add(m_n)

        active_physical_site_entries += len(s_gi)
        mol_site_list = [m_conc_list[s_gi[i]] * s_air[i] for i in range(len(s_gi))]
        utr_site_mass_sum = math.fsum(mol_site_list)
        utr_ka_weighted_sum = math.fsum(mol_site_list[i] * s_ka[i] for i in range(len(s_gi)))
        bg_pool_spos = -1
        if shared_bg_pool_active:
            bg_pool_spos = len(s_gi)
            s_gi.append(-1)
            s_air.append(1.0)
            s_ka.append(1.5)
            s_raw_eff.append(0.0)
            s_eff.append(0.0)
            s_meta.append(("__bg_pool__", "", 0, 0, "shared_background_pool", 1.0))
            s_has_kd.append(False)
            mol_site_list.append(bg_sink_cap)
        # Transient 80S-scanned CDS MRE decoy demand (`B-01`: seed-GC & ribosome-swept affinity, preserving zero-perturbation identity!)
        eff_cds_frac = max(0.0, float(cds_decoy_demand_fraction))
        eff_sponge_frac = max(0.0, float(nonconserved_seed_sponge_fraction))
        cds_pool_spos = -1
        cds_base_mol = 0.0
        cds_ka_val = 0.0
        if eff_cds_frac > 0.0 and use_target_dep and not bool(grp.get("is_masked_guide")):
            rep_m_name = str(m_entries[0][0]) if m_entries else ""
            rep_g_seq = seq_by_m_all.get(rep_m_name, "")
            mean_utr_ka = (utr_ka_weighted_sum / utr_site_mass_sum) if utr_site_mass_sum > 0.0 else 1.0
            tot_expr_mass_cds = _tot_expr_mass_const
            n_modeled_pos_cds = _n_modeled_pos_const
            cds_base_mol, cds_ka_val = _ec.compute_cds_decoy_demand_params(
                rep_g_seq,
                utr_site_mass_sum,
                tot_expr_mass_cds,
                mean_utr_ka,
                eff_cds_frac,
                modeled_expressed_genes=n_modeled_pos_cds,
                nonconserved_sponge_fraction=eff_sponge_frac,
                cds_sponge_overlap_mode=cds_sponge_overlap_mode,
            )
            if cds_base_mol > 0.0 and cds_ka_val > 0.0:
                cds_pool_spos = len(s_gi)
                s_gi.append(-2)
                s_air.append(1.0)
                s_ka.append(cds_ka_val)
                s_raw_eff.append(0.0)
                s_eff.append(0.0)
                s_meta.append(("__cds_decoy__", "", 0, 0, "cds_scanning_decoy", 1.0))
                s_has_kd.append(False)
                mol_site_list.append(cds_base_mol)
        # Conservation-deficit-corrected non-conserved 3'UTR & lncRNA seed sponge reservoir (`S1`, unified with CDS in `R-07`)
        sponge_pool_spos = -1
        sponge_base_mol = 0.0
        sponge_ka_val = 0.0
        if eff_sponge_frac > 0.0 and use_target_dep and not bool(grp.get("is_masked_guide")):
            rep_m_sp = str(m_entries[0][0]) if m_entries else ""
            rep_seq_sp = seq_by_m_all.get(rep_m_sp, "")
            mean_utr_ka_sp = (utr_ka_weighted_sum / utr_site_mass_sum) if utr_site_mass_sum > 0.0 else 1.25
            tot_expr_mass_sp = _tot_expr_mass_const
            n_modeled_pos_sp = _n_modeled_pos_const
            sponge_base_mol, sponge_ka_val = _ec.compute_nonconserved_seed_sponge_params(
                rep_seq_sp,
                utr_site_mass_sum,
                tot_expr_mass_sp,
                mean_utr_ka_sp,
                eff_sponge_frac,
                modeled_expressed_genes=n_modeled_pos_sp,
                expressed_mean_3utr_length_nt=expressed_mean_3utr_len_sp,
                shield_short_housekeeping_utrs=(str(local_accessibility_mode or "off").strip().lower() not in {"", "off", "none"}),
                cds_decoy_effective_demand=(cds_base_mol * cds_ka_val),
                cds_sponge_overlap_mode=cds_sponge_overlap_mode,
            )
            if sponge_base_mol > 0.0 and sponge_ka_val > 0.0:
                sponge_pool_spos = len(s_gi)
                s_gi.append(-3)
                s_air.append(1.0)
                s_ka.append(sponge_ka_val)
                s_raw_eff.append(0.0)
                s_eff.append(0.0)
                s_meta.append(("__seed_sponge__", "", 0, 0, "nonconserved_seed_sponge", 1.0))
                s_has_kd.append(False)
                mol_site_list.append(sponge_base_mol)

        if HAS_NUMPY:
            ka_arr: Any = np.asarray(s_ka, dtype=np.float64)
            mol_site_arr: Any = np.asarray(mol_site_list, dtype=np.float64)
        else:  # pragma: no cover
            ka_arr = s_ka
            mol_site_arr = mol_site_list

        active_group_records.append(
            {
                "rec_id": rec_id,
                "f_tot": f_tot,
                "f_free": f_tot,
                "members": m_entries,
                "all_member_names": tuple(m_n for m_n, _ in m_entries),
                "cur_rep_m_name": (str(m_entries[0][0]) if m_entries else ""),
                "utr_site_mass_sum": utr_site_mass_sum,
                "utr_ka_weighted_sum": utr_ka_weighted_sum,
                "is_masked_guide": bool(grp.get("is_masked_guide")),
                "_base_mol_list": list(mol_site_list),
                "owner_keys": owner_keys_grp,
                "fam_display": fam_display,
                "s_gi": s_gi,
                "s_air": s_air,
                "s_ka": s_ka,
                "s_raw_eff": s_raw_eff,
                "s_eff": s_eff,
                "s_meta": s_meta,
                "s_has_kd": s_has_kd,
                "s_mol": mol_site_list,
                "ka_arr": ka_arr,
                "mol_site": mol_site_arr,
                "bg_pool_spos": bg_pool_spos,
                "cds_pool_spos": cds_pool_spos,
                "cds_base_mol": cds_base_mol,
                "cds_ka": cds_ka_val,
                "sponge_pool_spos": sponge_pool_spos,
                "sponge_base_mol": sponge_base_mol,
                "sponge_ka": sponge_ka_val,
                "coupled_refs": {},  # s_pos -> (comp_id, r_pos)
                "multi_entry_comps": {},  # comp_id -> list[(s_pos, r_pos)] when same group has >=2 sites in one comp
            }
        )

    # Attach transcript-unspecified sites (`tx_key == ""`) to the gene's canonical transcript bucket when unique
    tx_keys_by_gi: dict[int, list[str]] = {}
    for gi_t, tx_t in list(transcript_sites_for_overlap.keys()):
        if tx_t:
            tx_keys_by_gi.setdefault(gi_t, []).append(tx_t)
    for gi_t, non_empty_txs in tx_keys_by_gi.items():
        if len(non_empty_txs) == 1 and (gi_t, "") in transcript_sites_for_overlap:
            unspec = transcript_sites_for_overlap.pop((gi_t, ""))
            transcript_sites_for_overlap[(gi_t, non_empty_txs[0])].extend(unspec)

    # Construct connected steric overlap components (exact 1D closed-interval graph with clearance `eff_steric_gap_nt` or exact-coordinate graph),
    # decomposed into isoform site-subset sub-populations so absent distal sites never inhibit short isoforms.
    coupled_components: list[dict[str, Any]] = []
    partial_overlap_comp_count = 0
    frechet_unidentifiable_comp_count = 0
    genes_with_overlapping_frechet: set[int] = set()
    max_frechet_width = 0.0
    isoform_cooccurrence_modes_seen: set[str] = set()
    is_coop_hamiltonian = eff_close_site_mode in {
        "proximate_cooperative",
        "boltzmann_cooperative",
        "boltzmann_cooperative_13nt",
    }
    eff_clash_gap_nt = resolve_effective_steric_clash_gap_nt(eff_steric_gap_nt, eff_close_site_mode)
    _min_clash_sp_solver = (eff_clash_gap_nt + 1) if eff_clash_gap_nt > 0 else 0
    comp_reach_nt_solver = resolve_interaction_horizon_nt(eff_steric_gap_nt, eff_close_site_mode)

    if eff_overlap_mode == "exact_coordinate_only":
        by_exact_coord: dict[tuple[int, str, int, int], list[tuple[int, int, int, int]]] = {}
        for (gi, tx_k), items in transcript_sites_for_overlap.items():
            for us_c, ue_c, rid, spos in items:
                by_exact_coord.setdefault((gi, tx_k, us_c, ue_c), []).append((us_c, ue_c, rid, spos))
        for (gi_c, _tx_k, _us_k, _ue_k), citems in sorted(by_exact_coord.items()):
            if len(citems) < 2:
                continue
            comp_id = len(coupled_components)
            m_len = len(citems)
            pred_zero = [0] * m_len
            u_air_vec = [float(active_group_records[rid]["s_air"][spos]) for _us, _ue, rid, spos in citems]
            subpops_c, iso_mode_c = _ec._build_component_isoform_subpopulations(
                genes[gi_c],
                citems,
                pred_zero,
                eff_overlap_mode,
                active_group_records,
                utr_isoform_profiles,
                site_isoform_ratios,
                steric_gap_nt=0,
            )
            if iso_mode_c != "explicit_utr_isoform_profiles":
                fw_c = _ec._compute_component_frechet_width(citems, u_air_vec, eff_overlap_mode)
                if fw_c > 1e-6:
                    frechet_unidentifiable_comp_count += 1
                    genes_with_overlapping_frechet.add(gi_c)
                    if fw_c > max_frechet_width:
                        max_frechet_width = fw_c
            isoform_cooccurrence_modes_seen.add(iso_mode_c)
            coupled_components.append(
                {
                    "comp_id": comp_id,
                    "gi": gi_c,
                    "m_conc": m_conc_list[gi_c],
                    "entries": citems,
                    "pred_idx": pred_zero,
                    "u_air": u_air_vec,
                    "subpops": subpops_c,
                    "isoform_mode": iso_mode_c,
                    "use_coop_tm": False,
                    "z_vals": [0.0] * m_len,
                    "thetas": [0.0] * m_len,
                }
            )
            for r_pos, (_us, _ue, rid, spos) in enumerate(citems):
                active_group_records[rid]["coupled_refs"][spos] = (comp_id, r_pos)
    elif eff_overlap_mode == "competitive":
        for (gi_c, _tx_k), items in sorted(transcript_sites_for_overlap.items()):
            if len(items) < 2:
                continue
            items_by_start = sorted(items, key=lambda x: (x[0], x[1], x[2], x[3]))
            raw_comps: list[list[tuple[int, int, int, int]]] = []
            cur_comp = [items_by_start[0]]
            cur_max_end = items_by_start[0][1]
            for it in items_by_start[1:]:
                if it[0] <= cur_max_end + comp_reach_nt_solver:
                    cur_comp.append(it)
                    if it[1] > cur_max_end:
                        cur_max_end = it[1]
                else:
                    if len(cur_comp) >= 2:
                        raw_comps.append(cur_comp)
                    cur_comp = [it]
                    cur_max_end = it[1]
            if len(cur_comp) >= 2:
                raw_comps.append(cur_comp)

            for rcomp in raw_comps:
                sorted_by_end = sorted(rcomp, key=lambda x: (x[1], x[0], x[2], x[3]))
                m_len = len(sorted_by_end)
                pred_idx: list[int] = []
                for r_one in range(1, m_len + 1):
                    s_r = sorted_by_end[r_one - 1][0]
                    p_r = 0
                    for q_one in range(r_one - 1, 0, -1):
                        if sorted_by_end[q_one - 1][1] + _min_clash_sp_solver < s_r:
                            p_r = q_one
                            break
                    pred_idx.append(p_r)
                if len({(x[0], x[1]) for x in sorted_by_end}) > 1:
                    partial_overlap_comp_count += 1
                u_air_vec = [float(active_group_records[rid]["s_air"][spos]) for _us, _ue, rid, spos in sorted_by_end]
                subpops_c, iso_mode_c = _ec._build_component_isoform_subpopulations(
                    genes[gi_c],
                    sorted_by_end,
                    pred_idx,
                    eff_overlap_mode,
                    active_group_records,
                    utr_isoform_profiles,
                    site_isoform_ratios,
                    steric_gap_nt=eff_clash_gap_nt,
                )
                for sp_item in subpops_c:
                    sp_spans = [(int(sorted_by_end[i_s][0]), int(sorted_by_end[i_s][1])) for i_s in sp_item["indices"]]
                    sp_item["spans"] = sp_spans
                    if is_coop_hamiltonian and len(sp_spans) >= 2:
                        sp_item["tm_topo"] = compile_transfer_matrix_topology(sp_spans, eff_clash_gap_nt, True)
                if not point_prediction_only and not skip_isoform_bounds_and_alloc and iso_mode_c != "explicit_utr_isoform_profiles":
                    fw_c = _ec._compute_component_frechet_width(sorted_by_end, u_air_vec, eff_overlap_mode)
                    if fw_c > 1e-6:
                        frechet_unidentifiable_comp_count += 1
                        genes_with_overlapping_frechet.add(gi_c)
                        if fw_c > max_frechet_width:
                            max_frechet_width = fw_c
                isoform_cooccurrence_modes_seen.add(iso_mode_c)
                comp_id = len(coupled_components)
                coupled_components.append(
                    {
                        "comp_id": comp_id,
                        "gi": gi_c,
                        "m_conc": m_conc_list[gi_c],
                        "entries": sorted_by_end,
                        "pred_idx": pred_idx,
                        "u_air": u_air_vec,
                        "subpops": subpops_c,
                        "isoform_mode": iso_mode_c,
                        "use_coop_tm": bool(is_coop_hamiltonian),
                        "z_vals": [0.0] * m_len,
                        "thetas": [0.0] * m_len,
                    }
                )
                per_rec_positions: dict[int, list[tuple[int, int]]] = {}
                for r_pos, (_us, _ue, rid, spos) in enumerate(sorted_by_end):
                    active_group_records[rid]["coupled_refs"][spos] = (comp_id, r_pos)
                    per_rec_positions.setdefault(rid, []).append((spos, r_pos))
                for rid, pos_list in per_rec_positions.items():
                    if len(pos_list) >= 2:
                        active_group_records[rid]["multi_entry_comps"][comp_id] = pos_list

    # Shared competitive unannotated background pool across BOTH indexed and unindexed guides (Reviewer Section 7B)
    if bg_sink_mode == "shared_competitive_pool" and bg_sink_cap > 0.0 and use_target_dep:
        bg_citems = [
            (0, 0, int(rec["rec_id"]), int(rec["bg_pool_spos"]))
            for rec in active_group_records
            if int(rec.get("bg_pool_spos", -1)) >= 0
        ]
        if len(bg_citems) >= 2:
            m_bg_len = len(bg_citems)
            comp_id_bg = len(coupled_components)
            pred_bg = [0] * m_bg_len
            idxs_bg = list(range(m_bg_len))
            coupled_components.append(
                {
                    "comp_id": comp_id_bg,
                    "gi": -1,
                    "m_conc": bg_sink_cap,
                    "entries": bg_citems,
                    "pred_idx": pred_bg,
                    "u_air": [1.0] * m_bg_len,
                    "subpops": [
                        {
                            "weight": 1.0,
                            "indices": idxs_bg,
                            "local_pos": {r_idx: r_idx for r_idx in idxs_bg},
                            "pred_idx": pred_bg,
                            "z_sub": [0.0] * m_bg_len,
                        }
                    ],
                    "isoform_mode": "shared_competitive_background_pool",
                    "z_vals": [0.0] * m_bg_len,
                    "thetas": [0.0] * m_bg_len,
                }
            )
            for r_pos_bg, (_us, _ue, rid_bg, spos_bg) in enumerate(bg_citems):
                active_group_records[rid_bg]["coupled_refs"][spos_bg] = (comp_id_bg, r_pos_bg)

    if "explicit_utr_isoform_profiles" in isoform_cooccurrence_modes_seen:
        isoform_cooccurrence_summary_mode = "explicit_utr_isoform_profiles"
    elif "nested_tandem_apa_monotonic" in isoform_cooccurrence_modes_seen:
        isoform_cooccurrence_summary_mode = "nested_tandem_apa_monotonic"
    else:
        isoform_cooccurrence_summary_mode = "uniform_single_population"

    shared_loci_count = len(coupled_components)
    if _skip_initial_solve_for_compiler:
        return (
            [],
            set(),
            {
                "_coupled_solver_snapshot": {
                    "genes": genes,
                    "g2i": g2i,
                    "m_conc_list": m_conc_list,
                    "m_conc_ss_by_gi": list(m_conc_list),
                    "active_group_records": active_group_records,
                    "coupled_components": coupled_components,
                    "eff_overlap_mode": eff_overlap_mode,
                    "eff_steric_gap_nt": eff_steric_gap_nt,
                    "eff_survival_formula": eff_survival_formula,
                    "eff_cal_mode": eff_cal_mode,
                    "is_baseline_state": is_baseline_state,
                    "eff_close_site_mode": eff_close_site_mode,
                    "kinetic_subpop_table": None,
                    "bg_sink_cap": bg_sink_cap,
                    "all_mirna_seqs": all_mirna_seqs,
                    "expressed_mean_3utr_len_sp": expressed_mean_3utr_len_sp,
                    "_tot_expr_mass_const": _tot_expr_mass_const,
                    "_n_modeled_pos_const": _n_modeled_pos_const,
                    "cds_decoy_demand_fraction": float(cds_decoy_demand_fraction),
                    "nonconserved_seed_sponge_fraction": float(nonconserved_seed_sponge_fraction),
                    "cds_sponge_overlap_mode": str(cds_sponge_overlap_mode),
                    "local_accessibility_mode": str(local_accessibility_mode),
                    "apo_ago2_turnover_ratio": float(tau_turn),
                    "f_eff": float(f_eff),
                    "use_loading_comp": bool(use_loading_comp),
                    "use_target_dep": bool(use_target_dep),
                    "max_mrna_molecules": int(max_mrna_molecules),
                    "mrna_profile": mrna_profile,
                }
            },
            {},
        )
    solver_steps_total = 0
    coupled_outer_iterations = 0
    _warm_batched_plan: dict[str, Any] | None = None
    _warm_h_inv: Any = None
    _warm_h_nck: int = -1

    def _eval_subpop_thetas_unified(comp: dict[str, Any], sp_obj: dict[str, Any], z_sub: list[float]) -> list[float]:
        if comp.get("use_coop_tm"):
            if len(z_sub) == 2:
                om2_c = sp_obj.get("_om2_fast")
                if om2_c is None:
                    spans_2 = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
                    (s0_f, e0_f), (s1_f, e1_f) = spans_2[0], spans_2[1]
                    if 0 < e0_f <= e1_f and s0_f <= e0_f and s1_f <= e1_f:
                        om2_c = cooperative_boltzmann_factor(
                            int(s1_f) - int(e0_f) - 1,
                            steric_gap_nt=eff_clash_gap_nt,
                            close_site_mode=eff_close_site_mode,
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
                spans_sp,
                z_sub,
                steric_gap_nt=eff_steric_gap_nt,
                close_site_mode=eff_close_site_mode,
                compute_cov=False,
                precompiled_topology=sp_obj.get("tm_topo"),
            )
            return th_tm
        return _eval_interval_dp_occupancies(sp_obj["pred_idx"], z_sub)

    def _eval_subpop_lnz_thetas_only_unified(
        comp: dict[str, Any], sp_obj: dict[str, Any], z_sub: list[float]
    ) -> tuple[float, list[float]]:
        if comp.get("use_coop_tm"):
            spans_sp = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
            ln_zm, th_tm, _ = eval_cooperative_transfer_matrix(
                spans_sp,
                z_sub,
                steric_gap_nt=eff_steric_gap_nt,
                close_site_mode=eff_close_site_mode,
                compute_cov=False,
                precompiled_topology=sp_obj.get("tm_topo"),
            )
            return ln_zm, th_tm
        return _ec._eval_interval_dp_lnz_and_occupancies(sp_obj["pred_idx"], z_sub)

    def _eval_subpop_lnz_thetas_cov_unified(
        comp: dict[str, Any], sp_obj: dict[str, Any], z_sub: list[float]
    ) -> tuple[float, list[float], list[list[float]]]:
        if comp.get("use_coop_tm"):
            spans_sp = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
            ln_zm, th_tm, cov_tm = eval_cooperative_transfer_matrix(
                spans_sp,
                z_sub,
                steric_gap_nt=eff_steric_gap_nt,
                close_site_mode=eff_close_site_mode,
                compute_cov=True,
                precompiled_topology=sp_obj.get("tm_topo"),
            )
            return ln_zm, th_tm, (cov_tm or [[0.0] * len(z_sub) for _ in range(len(z_sub))])
        return _eval_interval_dp_lnz_occupancies_and_cov(sp_obj["pred_idx"], z_sub)

    def _eval_subpop_marginal_ratio_ba_unified(
        comp: dict[str, Any], sp_obj: dict[str, Any], loc_i: int
    ) -> float:
        cached_ba = sp_obj.get("cached_ba")
        if cached_ba is not None:
            return float(cached_ba[loc_i])
        if comp.get("use_coop_tm"):
            z_cur = sp_obj["z_sub"]
            if len(z_cur) <= 1:
                return 1.0
            spans_sp = sp_obj.get("spans") or [(int(comp["entries"][i][0]), int(comp["entries"][i][1])) for i in sp_obj["indices"]]
            ba_all = eval_subpop_all_marginal_ba_ratios(
                spans_sp,
                z_cur,
                steric_gap_nt=eff_steric_gap_nt,
                close_site_mode=eff_close_site_mode,
                precompiled_topology=sp_obj.get("tm_topo"),
            )
            sp_obj["cached_ba"] = ba_all
            return float(ba_all[loc_i])
        ba_dp = [_interval_dp_marginal_ratio_ba(sp_obj["pred_idx"], sp_obj["z_sub"], k_l) for k_l in range(len(sp_obj["z_sub"]))]
        sp_obj["cached_ba"] = ba_dp
        return float(ba_dp[loc_i])

    def _eval_component_conditional_thetas(comp: dict[str, Any], z_full: list[float]) -> list[float]:
        """Compute isoform-mixture conditional occupancy `tilde_theta_r = (1/u_r) * sum_{M ni r} w_M * theta_r^(M)`."""
        subpops = comp["subpops"]
        u_air_c: list[float] = comp["u_air"]
        m_c = len(z_full)
        if len(subpops) == 1 and len(subpops[0]["indices"]) == m_c:
            sp0 = subpops[0]
            sp0["z_sub"] = list(z_full)
            sp0["cached_ba"] = None
            w0 = float(sp0["weight"])
            th0 = _eval_subpop_thetas_unified(comp, sp0, z_full)
            return [th0[r_i] * (w0 / max(1e-300, u_air_c[r_i])) for r_i in range(m_c)]

        weighted_bar = [0.0] * m_c
        for sp_obj in subpops:
            w_k = float(sp_obj["weight"])
            idxs_k: list[int] = sp_obj["indices"]
            z_sub = [z_full[r_idx] for r_idx in idxs_k]
            sp_obj["z_sub"] = z_sub
            sp_obj["cached_ba"] = None
            if len(idxs_k) == 1:
                z0 = z_sub[0]
                weighted_bar[idxs_k[0]] += w_k * (z0 / (1.0 + z0))
            else:
                th_sub = _eval_subpop_thetas_unified(comp, sp_obj, z_sub)
                for loc_i, r_idx in enumerate(idxs_k):
                    weighted_bar[r_idx] += w_k * th_sub[loc_i]
        return [weighted_bar[r_i] / max(1e-300, u_air_c[r_i]) for r_i in range(m_c)]

    def _refresh_all_component_thetas() -> float:
        max_th_delta = 0.0
        for comp in coupled_components:
            entries = comp["entries"]
            z_v = comp["z_vals"]
            for r_i, (_us, _ue, rid, spos) in enumerate(entries):
                rec_r = active_group_records[rid]
                z_v[r_i] = rec_r["s_ka"][spos] * float(rec_r["f_free"])
            new_th = _eval_component_conditional_thetas(comp, z_v)
            old_th = comp["thetas"]
            for r_i in range(len(new_th)):
                d_th = abs(new_th[r_i] - old_th[r_i])
                if d_th > max_th_delta:
                    max_th_delta = d_th
            comp["thetas"] = new_th
        return max_th_delta

    def _sync_subpop_z_for_comp(comp: dict[str, Any]) -> None:
        z_v = comp["z_vals"]
        for sp_obj in comp["subpops"]:
            sp_obj["z_sub"] = [z_v[r_idx] for r_idx in sp_obj["indices"]]
            sp_obj["cached_ba"] = None

    def _compute_max_coupled_mass_residual(c_recs: list[dict[str, Any]]) -> float:
        max_res = 0.0
        for rec in c_recs:
            f_fr = float(rec["f_free"])
            c_refs_chk: dict[int, tuple[int, int]] = rec["coupled_refs"]
            if HAS_NUMPY:
                occ_chk = (rec["ka_arr"] * f_fr) / (1.0 + rec["ka_arr"] * f_fr)
                for spos, (cid, rpos) in c_refs_chk.items():
                    occ_chk[spos] = coupled_components[cid]["thetas"][rpos]
                bnd_chk = float(np.sum(rec["mol_site"] * occ_chk))
            else:  # pragma: no cover
                bnd_chk = 0.0
                for spos in range(len(rec["s_ka"])):
                    if spos in c_refs_chk:
                        cid, rpos = c_refs_chk[spos]
                        th_s = coupled_components[cid]["thetas"][rpos]
                    else:
                        kf = rec["s_ka"][spos] * f_fr
                        th_s = kf / (1.0 + kf)
                    bnd_chk += rec["s_mol"][spos] * th_s
            res_r = abs((f_fr + bnd_chk) - float(rec["f_tot"]))
            if not math.isfinite(res_r):
                return math.inf
            if res_r > max_res:
                max_res = res_r
        return max_res

    if active_group_records:
        if not use_target_dep:
            for rec in active_group_records:
                rec["f_free"] = rec["f_tot"]
            _refresh_all_component_thetas()
        else:
            coupled_recs: list[dict[str, Any]] = []
            for rec in active_group_records:
                warm_x0: float | None = None
                if initial_f_free_by_guide:
                    wx = math.fsum(max(0.0, float(initial_f_free_by_guide.get(mn_w, 0.0))) for mn_w, _fm_w in rec["members"])
                    if 0.0 < wx < float(rec["f_tot"]):
                        warm_x0 = wx
                if not rec["coupled_refs"]:
                    f_init, stp = _solve_1d_langmuir_free_guide(rec["mol_site"], rec["ka_arr"], rec["f_tot"], x_init=warm_x0)
                    solver_steps_total += stp
                    rec["f_free"] = f_init
                else:
                    if warm_x0 is not None:
                        rec["f_free"] = warm_x0
                    else:
                        f_init, stp = _solve_1d_langmuir_free_guide(rec["mol_site"], rec["ka_arr"], rec["f_tot"])
                        solver_steps_total += stp
                        rec["f_free"] = f_init
                    c_refs_pre: dict[int, tuple[int, int]] = rec["coupled_refs"]
                    unc_ka_l = [rec["s_ka"][sp_i] for sp_i in range(len(rec["s_ka"])) if sp_i not in c_refs_pre]
                    unc_mol_l = [rec["s_mol"][sp_i] for sp_i in range(len(rec["s_ka"])) if sp_i not in c_refs_pre]
                    rec["unc_ka_list"] = unc_ka_l
                    rec["unc_mol_list"] = unc_mol_l
                    if HAS_NUMPY:
                        rec["unc_ka_np"] = np.asarray(unc_ka_l, dtype=np.float64)
                        rec["unc_mol_np"] = np.asarray(unc_mol_l, dtype=np.float64)
                    coupled_recs.append(rec)

            _defer_coupled_solve_to_kinetic_loop = bool(
                HAS_NUMPY
                and eff_survival_formula == "coupled_steady_state_kinetic"
                and not is_baseline_state
                and eff_cal_mode == "baseline_calibrated"
                and baseline_subpop_calibration_by_gene is not None
            )
            if coupled_recs and not _defer_coupled_solve_to_kinetic_loop:
                _refresh_all_component_thetas()
                max_occ_delta = 0.0 if HAS_NUMPY else 1.0
                max_mass_res = _compute_max_coupled_mass_residual(coupled_recs)
                if only_coupled_snapshot and max_mass_res <= 1e-10:
                    max_mass_res = 0.0
                prev_gs_res = math.inf

                for sweep_idx in range(0 if HAS_NUMPY else 120):
                    if max_occ_delta <= 1e-13 and max_mass_res <= 1e-13:
                        break
                    coupled_outer_iterations += 1
                    damping = 1.0 if sweep_idx < 30 else 0.70
                    for rec in coupled_recs:
                        f_old = float(rec["f_free"])
                        f_tot_r = float(rec["f_tot"])
                        c_refs: dict[int, tuple[int, int]] = rec["coupled_refs"]
                        multi_map: dict[int, list[tuple[int, int]]] = rec["multi_entry_comps"]
                        has_hetero_subpops = any(
                            len(coupled_components[cid]["subpops"]) > 1 for cid, _rp in c_refs.values()
                        )

                        if not multi_map and not has_hetero_subpops:
                            eff_ka_list = list(rec["s_ka"])
                            for spos, (cid, rpos) in c_refs.items():
                                comp_c = coupled_components[cid]
                                sp0 = comp_c["subpops"][0]
                                loc_idx = sp0["local_pos"][rpos]
                                ba_ratio = _eval_subpop_marginal_ratio_ba_unified(comp_c, sp0, loc_idx)
                                eff_ka_list[spos] = rec["s_ka"][spos] * ba_ratio
                            eff_ka_arg: Any = (
                                np.asarray(eff_ka_list, dtype=np.float64) if HAS_NUMPY else eff_ka_list
                            )
                            f_target, stp = _solve_1d_langmuir_free_guide(
                                rec["mol_site"], eff_ka_arg, f_tot_r, x_init=f_old
                            )
                            solver_steps_total += stp
                        elif not multi_map:
                            exp_mol: list[float] = []
                            exp_ka: list[float] = []
                            for spos in range(len(rec["s_ka"])):
                                ka_s = rec["s_ka"][spos]
                                if spos not in c_refs:
                                    exp_mol.append(rec["s_mol"][spos])
                                    exp_ka.append(ka_s)
                                else:
                                    cid, rpos = c_refs[spos]
                                    comp_c = coupled_components[cid]
                                    m_g = float(comp_c["m_conc"])
                                    for sp_obj in comp_c["subpops"]:
                                        loc_map = sp_obj["local_pos"]
                                        if rpos not in loc_map:
                                            continue
                                        loc_i = loc_map[rpos]
                                        ba_k = _eval_subpop_marginal_ratio_ba_unified(comp_c, sp_obj, loc_i)
                                        exp_mol.append(m_g * float(sp_obj["weight"]))
                                        exp_ka.append(ka_s * ba_k)
                            mol_arg: Any = np.asarray(exp_mol, dtype=np.float64) if HAS_NUMPY else exp_mol
                            ka_arg: Any = np.asarray(exp_ka, dtype=np.float64) if HAS_NUMPY else exp_ka
                            f_target, stp = _solve_1d_langmuir_free_guide(
                                mol_arg, ka_arg, f_tot_r, x_init=f_old
                            )
                            solver_steps_total += stp
                        else:
                            multi_spos_set = {sp for plist in multi_map.values() for sp, _rp in plist}
                            single_mol: list[float] = []
                            single_eff_ka: list[float] = []
                            for spos in range(len(rec["s_ka"])):
                                if spos in multi_spos_set:
                                    continue
                                ka_s = rec["s_ka"][spos]
                                if spos in c_refs:
                                    cid, rpos = c_refs[spos]
                                    comp_c = coupled_components[cid]
                                    m_g = float(comp_c["m_conc"])
                                    for sp_obj in comp_c["subpops"]:
                                        loc_map = sp_obj["local_pos"]
                                        if rpos not in loc_map:
                                            continue
                                        loc_i = loc_map[rpos]
                                        ba_r = _eval_subpop_marginal_ratio_ba_unified(comp_c, sp_obj, loc_i)
                                        single_mol.append(m_g * float(sp_obj["weight"]))
                                        single_eff_ka.append(ka_s * ba_r)
                                else:
                                    single_mol.append(rec["s_mol"][spos])
                                    single_eff_ka.append(ka_s)

                            use_np_single = HAS_NUMPY and len(single_mol) >= 16
                            sm_np = np.asarray(single_mol, dtype=np.float64) if use_np_single else None
                            sk_np = np.asarray(single_eff_ka, dtype=np.float64) if use_np_single else None

                            def _eval_multi_mass_res_and_slope(x_val: float) -> tuple[float, float]:
                                if use_np_single and sm_np is not None and sk_np is not None:
                                    kx = sk_np * x_val
                                    dn_s = 1.0 + kx
                                    bnd_s = float(np.sum(sm_np * (kx / dn_s)))
                                    slp_s = 1.0 + float(np.sum((sm_np * sk_np) / (dn_s * dn_s)))
                                else:
                                    bnd_s = 0.0
                                    slp_s = 1.0
                                    for i_s in range(len(single_mol)):
                                        ki = single_eff_ka[i_s]
                                        kx_i = ki * x_val
                                        dn_i = 1.0 + kx_i
                                        mi = single_mol[i_s]
                                        bnd_s += mi * (kx_i / dn_i)
                                        slp_s += (mi * ki) / (dn_i * dn_i)
                                bnd_m = 0.0
                                for cid, plist in multi_map.items():
                                    comp_c = coupled_components[cid]
                                    z_trial = list(comp_c["z_vals"])
                                    for sp_m, rp_m in plist:
                                        z_trial[rp_m] = rec["s_ka"][sp_m] * x_val
                                    th_trial = _eval_component_conditional_thetas(comp_c, z_trial)
                                    _sync_subpop_z_for_comp(comp_c)
                                    for sp_m, rp_m in plist:
                                        bnd_m += rec["s_mol"][sp_m] * th_trial[rp_m]
                                        if x_val > 0.0:
                                            slp_s += rec["s_mol"][sp_m] * (th_trial[rp_m] * (1.0 - min(1.0, th_trial[rp_m]))) / x_val
                                        else:
                                            slp_s += rec["s_mol"][sp_m] * rec["s_ka"][sp_m]
                                return (x_val + bnd_s + bnd_m - f_tot_r), slp_s

                            lo_b, hi_b = 0.0, f_tot_r
                            cur_x = min(hi_b, max(lo_b, f_old if 0.0 < f_old < f_tot_r else 0.5 * f_tot_r))
                            tol_x = 1e-15 * max(1.0, f_tot_r)
                            for _bstep in range(36):
                                solver_steps_total += 1
                                res_x, slp_x = _eval_multi_mass_res_and_slope(cur_x)
                                if abs(res_x) <= tol_x or (hi_b - lo_b) <= tol_x:
                                    f_target = cur_x
                                    break
                                if res_x < 0.0:
                                    lo_b = cur_x
                                else:
                                    hi_b = cur_x
                                nw_x = cur_x - (res_x / max(1.0, slp_x))
                                if lo_b < nw_x < hi_b and abs(nw_x - cur_x) < 0.75 * (hi_b - lo_b):
                                    cur_x = nw_x
                                else:
                                    cur_x = 0.5 * (lo_b + hi_b)
                            else:
                                f_target = 0.5 * (lo_b + hi_b)

                        f_new = f_target if damping >= 0.999 else (f_old + damping * (f_target - f_old))
                        rec["f_free"] = f_new
                        touched_cids: set[int] = set()
                        for spos, (cid, rpos) in c_refs.items():
                            coupled_components[cid]["z_vals"][rpos] = rec["s_ka"][spos] * f_new
                            touched_cids.add(cid)
                        for cid_t in touched_cids:
                            _sync_subpop_z_for_comp(coupled_components[cid_t])

                    max_occ_delta = _refresh_all_component_thetas()
                    max_mass_res = _compute_max_coupled_mass_residual(coupled_recs)
                    if max_occ_delta <= 1e-13 and max_mass_res <= 1e-13:
                        break
                    # Hand off early to quadratically convergent convex Newton-Raphson after warm-start sweeps
                    if sweep_idx >= 8 and max_mass_res > 0.45 * prev_gs_res:
                        break
                    prev_gs_res = max_mass_res

                # Strictly convex grand-potential Newton-Raphson polish in log-free-guide variables `u_c = ln F_c^free`
                # using direct log-domain occupancy covariances `Cov_M(I_a, I_b)` without partition-sum overflow.
                if max_occ_delta > 1e-13 or max_mass_res > 1e-13:
                    n_c_recs = len(coupled_recs)
                    rid_to_cidx = {int(rec["rec_id"]): idx_c for idx_c, rec in enumerate(coupled_recs)}
                    batched_nw_plan = (
                        compile_batched_coop_newton_plan(
                            coupled_recs,
                            coupled_components,
                            active_group_records,
                            steric_gap_nt=eff_steric_gap_nt,
                            close_site_mode=eff_close_site_mode,
                        )
                        if HAS_NUMPY
                        else None
                    )

                    def _safe_log1p_pos(x_pos: float) -> float:
                        if x_pos <= 0.0:
                            return 0.0
                        return math.log1p(x_pos) if x_pos < 1e8 else (math.log(x_pos) + 1.0 / x_pos)

                    def _eval_convex_potential_grad_and_spd_hessian(
                        u_vec: list[float],
                        *,
                        compute_hess: bool = True,
                    ) -> tuple[float, list[float], Any]:
                        if batched_nw_plan is not None and HAS_NUMPY:
                            phi_b, g_np_b, h_flat_b, f_vec_b = eval_batched_coop_newton_step(
                                batched_nw_plan,
                                u_vec,
                                compute_grad=True,
                                compute_hess=compute_hess,
                                cap_f_to_ftot=False,
                            )
                            h_np_b = h_flat_b.reshape((n_c_recs, n_c_recs)) if (compute_hess and h_flat_b is not None) else None
                            for comp in batched_nw_plan["other_comps"]:
                                entries = comp["entries"]
                                m_g = float(comp["m_conc"])
                                z_full_n = [
                                    active_group_records[rid]["s_ka"][spos]
                                    * (
                                        f_vec_b[rid_to_cidx[rid]]
                                        if rid in rid_to_cidx
                                        else float(active_group_records[rid]["f_free"])
                                    )
                                    for _us, _ue, rid, spos in entries
                                ]
                                for sp_obj in comp["subpops"]:
                                    w_k = float(sp_obj["weight"])
                                    if w_k <= 0.0:
                                        continue
                                    idxs_k = sp_obj["indices"]
                                    z_sub_n = [z_full_n[r_idx] for r_idx in idxs_k]
                                    mol_w = m_g * w_k
                                    if h_np_b is None:
                                        ln_zm, th_sub = _eval_subpop_lnz_thetas_only_unified(comp, sp_obj, z_sub_n)
                                        phi_b += mol_w * ln_zm
                                        for a_loc, r_a in enumerate(idxs_k):
                                            ca = rid_to_cidx.get(entries[r_a][2])
                                            if ca is not None:
                                                g_np_b[ca] += mol_w * th_sub[a_loc]
                                    else:
                                        ln_zm, th_sub, cov_sub = _eval_subpop_lnz_thetas_cov_unified(comp, sp_obj, z_sub_n)
                                        phi_b += mol_w * ln_zm
                                        for a_loc, r_a in enumerate(idxs_k):
                                            ca = rid_to_cidx.get(entries[r_a][2])
                                            if ca is None:
                                                continue
                                            g_np_b[ca] += mol_w * th_sub[a_loc]
                                            row_cov = cov_sub[a_loc]
                                            for b_loc, r_b in enumerate(idxs_k):
                                                cb = rid_to_cidx.get(entries[r_b][2])
                                                if cb is not None:
                                                    h_np_b[ca, cb] += mol_w * row_cov[b_loc]
                            return phi_b, g_np_b.tolist(), h_np_b

                        phi_val = 0.0
                        grad_u = [0.0] * n_c_recs
                        hess_u = [[0.0] * n_c_recs for _ in range(n_c_recs)] if compute_hess else None
                        f_vec = [math.exp(max(-700.0, min(50.0, u_c))) for u_c in u_vec]
                        for idx_c, rec in enumerate(coupled_recs):
                            uc = u_vec[idx_c]
                            fc = f_vec[idx_c]
                            f_tot_c = float(rec["f_tot"])
                            if HAS_NUMPY and len(rec["unc_ka_list"]) > 0:
                                kf_np = rec["unc_ka_np"] * fc
                                dn_np = 1.0 + kf_np
                                th_np = kf_np / dn_np
                                mol_np = rec["unc_mol_np"]
                                bnd_unc = float(np.sum(mol_np * th_np))
                                diag_u = (fc + float(np.sum(mol_np * (th_np / dn_np)))) if compute_hess else 0.0
                                phi_unc = (fc - f_tot_c * uc) + float(
                                    np.sum(mol_np * np.where(kf_np < 1e8, np.log1p(kf_np), np.log(np.maximum(1.0, kf_np)) + 1.0 / np.maximum(1.0, kf_np)))
                                )
                            else:
                                bnd_unc = 0.0
                                diag_u = fc
                                phi_unc = fc - f_tot_c * uc
                                unc_kas = rec["unc_ka_list"]
                                unc_mols = rec["unc_mol_list"]
                                for u_i in range(len(unc_kas)):
                                    kf = unc_kas[u_i] * fc
                                    dn = 1.0 + kf
                                    th_unc = kf / dn
                                    mol_s = unc_mols[u_i]
                                    bnd_unc += mol_s * th_unc
                                    if compute_hess:
                                        diag_u += mol_s * (th_unc / dn)
                                    phi_unc += mol_s * _safe_log1p_pos(kf)
                            phi_val += phi_unc
                            grad_u[idx_c] = fc + bnd_unc - f_tot_c
                            if hess_u is not None:
                                hess_u[idx_c][idx_c] = diag_u

                        for comp in coupled_components:
                            entries = comp["entries"]
                            m_g = float(comp["m_conc"])
                            z_full_n = [
                                active_group_records[rid]["s_ka"][spos]
                                * (
                                    f_vec[rid_to_cidx[rid]]
                                    if rid in rid_to_cidx
                                    else float(active_group_records[rid]["f_free"])
                                )
                                for _us, _ue, rid, spos in entries
                            ]
                            for sp_obj in comp["subpops"]:
                                w_k = float(sp_obj["weight"])
                                idxs_k: list[int] = sp_obj["indices"]
                                z_sub_n = [z_full_n[r_idx] for r_idx in idxs_k]
                                mol_w = m_g * w_k
                                if hess_u is None:
                                    ln_zm, th_sub = _eval_subpop_lnz_thetas_only_unified(comp, sp_obj, z_sub_n)
                                    phi_val += mol_w * ln_zm
                                    for a_loc, r_a in enumerate(idxs_k):
                                        ca = rid_to_cidx.get(entries[r_a][2])
                                        if ca is not None:
                                            grad_u[ca] += mol_w * th_sub[a_loc]
                                else:
                                    ln_zm, th_sub, cov_sub = _eval_subpop_lnz_thetas_cov_unified(comp, sp_obj, z_sub_n)
                                    phi_val += mol_w * ln_zm
                                    for a_loc, r_a in enumerate(idxs_k):
                                        _us_a, _ue_a, rid_a, _spos_a = entries[r_a]
                                        ca = rid_to_cidx.get(rid_a)
                                        if ca is None:
                                            continue
                                        grad_u[ca] += mol_w * th_sub[a_loc]
                                        row_cov = cov_sub[a_loc]
                                        row_hess = hess_u[ca]
                                        for b_loc, r_b in enumerate(idxs_k):
                                            _us_b, _ue_b, rid_b, _spos_b = entries[r_b]
                                            cb = rid_to_cidx.get(rid_b)
                                            if cb is not None:
                                                row_hess[cb] += mol_w * row_cov[b_loc]
                        return phi_val, grad_u, hess_u

                    _warm_batched_plan = batched_nw_plan
                    f_tots = [float(rec["f_tot"]) for rec in coupled_recs]
                    u_maxs = [math.log(max(1e-300, ft)) for ft in f_tots]
                    u_cur = [
                        min(u_maxs[i], math.log(max(1e-300, float(coupled_recs[i]["f_free"]))))
                        for i in range(n_c_recs)
                    ]
                    prev_norm_0: float | None = None
                    force_hess_0 = True
                    for _nw_iter in range(45):
                        coupled_outer_iterations += 1
                        solver_steps_total += n_c_recs
                        used_chord_0 = False
                        delta_u: list[float] = []
                        if (
                            HAS_NUMPY
                            and batched_nw_plan is not None
                            and n_c_recs >= 8
                            and not force_hess_0
                            and _warm_h_inv is not None
                        ):
                            cur_phi, g_vec, _ = _eval_convex_potential_grad_and_spd_hessian(u_cur, compute_hess=False)
                            cur_norm = max((abs(v) for v in g_vec), default=0.0)
                            if cur_norm <= 1e-14:
                                break
                            if prev_norm_0 is None or cur_norm <= 0.70 * prev_norm_0:
                                g_arr_0 = np.asarray(g_vec, dtype=np.float64)
                                du_np_0 = _warm_h_inv @ (-g_arr_0)
                                gdot_0 = float(np.dot(g_arr_0, du_np_0))
                                if math.isfinite(gdot_0) and gdot_0 < -1e-30:
                                    delta_u = du_np_0.tolist()
                                    used_chord_0 = True
                            if not used_chord_0:
                                force_hess_0 = True
                        if not used_chord_0:
                            cur_phi, g_vec, h_mat = _eval_convex_potential_grad_and_spd_hessian(u_cur, compute_hess=True)
                            assert h_mat is not None
                            cur_norm = max((abs(v) for v in g_vec), default=0.0)
                            if cur_norm <= 1e-14:
                                if HAS_NUMPY and n_c_recs >= 8 and _warm_h_inv is None:
                                    try:
                                        h_np_s0 = np.array(h_mat, dtype=np.float64, copy=True)
                                        h_np_s0.flat[:: n_c_recs + 1] += 1e-18
                                        _warm_h_inv = np.linalg.inv(h_np_s0)
                                        _warm_h_nck = n_c_recs
                                    except Exception:
                                        pass
                                break
                            neg_g = [-v for v in g_vec]
                            if HAS_NUMPY and n_c_recs >= 8:
                                try:
                                    h_np_s0 = np.array(h_mat, dtype=np.float64, copy=True)
                                    h_np_s0.flat[:: n_c_recs + 1] += 1e-18
                                    _warm_h_inv = np.linalg.inv(h_np_s0)
                                    _warm_h_nck = n_c_recs
                                    force_hess_0 = False
                                    delta_u = (_warm_h_inv @ np.asarray(neg_g, dtype=np.float64)).tolist()
                                except Exception:
                                    _warm_h_inv = None
                                    delta_u = _solve_spd_linear_system_cholesky(
                                        h_mat.tolist() if hasattr(h_mat, "tolist") else h_mat, neg_g
                                    )
                            else:
                                delta_u = _solve_spd_linear_system_cholesky(
                                    h_mat.tolist() if hasattr(h_mat, "tolist") else h_mat, neg_g
                                )
                        prev_norm_0 = cur_norm
                        max_du = max((abs(v) for v in delta_u), default=0.0)
                        alpha = min(1.0, 12.0 / max_du) if max_du > 12.0 else 1.0
                        accepted_u: list[float] | None = None
                        for _ls in range(22):
                            u_trial = [
                                min(u_maxs[i], max(-700.0, u_cur[i] + alpha * delta_u[i]))
                                for i in range(n_c_recs)
                            ]
                            trial_phi, g_trial, _ = _eval_convex_potential_grad_and_spd_hessian(u_trial, compute_hess=False)
                            trial_norm = max((abs(v) for v in g_trial), default=0.0)
                            dir_deriv = math.fsum(g_vec[i] * (u_trial[i] - u_cur[i]) for i in range(n_c_recs))
                            if (
                                trial_norm < cur_norm
                                or trial_norm <= 1e-14
                                or (dir_deriv < 0.0 and trial_phi <= cur_phi + 1e-4 * dir_deriv)
                            ):
                                accepted_u = u_trial
                                break
                            alpha *= 0.5
                        if accepted_u is None:
                            if used_chord_0:
                                force_hess_0 = True
                                continue
                            break
                        if alpha < 0.25:
                            force_hess_0 = True
                        u_cur = accepted_u

                    for idx_c, rec in enumerate(coupled_recs):
                        rec["f_free"] = min(f_tots[idx_c], math.exp(u_cur[idx_c]))
                    max_occ_delta = _refresh_all_component_thetas()
                    max_mass_res = _compute_max_coupled_mass_residual(coupled_recs)

    # Coupled steady-state kinetic target-concentration update (Reviewer Item 6):
    #   - Under `baseline_calibrated`: measured baseline `M_g^(A)` and isoform shares `w_{g,r}^(A)` are ALREADY at
    #     post-endogenous-miRNA steady state (`M_{g,r}^(A) = M_g^(A) * w_{g,r}^(A)`, calibrating synthesis/basal-decay
    #     `C_{g,r} = M_{g,r}^(A) / S_{g,r}(f^(A))`), so State B solves `M_{g,r}^(B) = M_{g,r}^(A) * S_{g,r}(f^(B)) / S_{g,r}^(A)`
    #     PER ISOFORM SUBPOPULATION!
    #   - Under `unrepressed_input` (or standalone single-state calls without baseline calibration): `C_{g,r} = M_g^(0) * w_{g,r}^(0)`,
    #     solving `M_{g,r}^ss = M_g^(0) * w_{g,r}^(0) * S_{g,r}(f)` PER ISOFORM SUBPOPULATION so selective degradation of
    #     long 3'UTR isoforms shifts both total mRNA and surviving isoform composition!
    #   - Independently verifies BOTH AGO2 mass-conservation residual (`<= 1e-13`) AND mRNA steady-state residual (`<= 1e-12`)
    #     at the final converged state.
    coupled_kinetic_mrna_iters = 0
    mrna_steady_state_applicable = bool(eff_survival_formula == "coupled_steady_state_kinetic" and use_target_dep)
    mrna_steady_state_max_residual: float | str = 0.0 if mrna_steady_state_applicable else "not_applicable"
    mrna_steady_state_converged: bool | str = True if mrna_steady_state_applicable else "not_applicable"
    baseline_subpop_cal_out: dict[str, dict[str, Any]] | None = None
    kinetic_surv_override_by_gi: dict[int, float] = {}
    kinetic_rep_alloc_by_gi: dict[int, dict[str, float]] = {}
    surviving_isoform_shares_by_gene: dict[str, list[float]] = {}
    kinetic_subpop_table_snap: dict[int, tuple[bool, float, list[tuple[float, float, float, list[int]]]]] = {}
    m_conc_ss_by_gi = list(m_conc_list)

    _dose_re_solver_fn: Any = None
    if eff_survival_formula == "coupled_steady_state_kinetic":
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

        _surv_floor_kin = math.pow(2.0, -4.5)

        def _eval_kin_subpop_surv(
            has_exp_k: bool,
            g_sites_k: list[tuple[int, int]],
            jl_k: list[int],
            collect_alloc: bool = False,
        ) -> tuple[float, dict[str, float]]:
            if not jl_k:
                return 1.0, {}
            if len(jl_k) == 1:
                rid_0, spos_0 = g_sites_k[jl_k[0]]
                rec_0 = active_group_records[rid_0]
                z_0 = float(rec_0["s_ka"][spos_0]) * float(rec_0["f_free"])
                if z_0 <= 0.0:
                    return 1.0, {}
                th_0 = z_0 / (1.0 + z_0)
                raw_e0 = float(rec_0["s_raw_eff"][spos_0])
                rate_0 = (math.pow(2.0, min(4.5, max(0.0, raw_e0))) - 1.0) * th_0
                st_1 = max(_surv_floor_kin, min(1.0, 1.0 / (1.0 + max(0.0, rate_0))))
                if not collect_alloc or (1.0 - st_1) <= 0.0 or (th_0 * raw_e0) <= 1e-15:
                    return st_1, {}
                ft_0 = max(1e-300, float(rec_0["f_tot"]))
                return st_1, {mn_0: fm_0 / ft_0 for mn_0, fm_0 in rec_0["members"]}
            if len(jl_k) == 2 and eff_overlap_mode == "competitive":
                r0_k, s0_k = g_sites_k[jl_k[0]]
                r1_k, s1_k = g_sites_k[jl_k[1]]
                rec0_k = active_group_records[r0_k]
                rec1_k = active_group_records[r1_k]
                _g0, tx0_k, us0_k, ue0_k, _st0, _ug0 = rec0_k["s_meta"][s0_k]
                _g1, tx1_k, us1_k, ue1_k, _st1, _ug1 = rec1_k["s_meta"][s1_k]
                if ue0_k > 0 and ue1_k > 0 and us0_k <= ue0_k and us1_k <= ue1_k:
                    tb0 = "" if has_exp_k else (tx0_k.split(".", 1)[0] if tx0_k else "")
                    tb1 = "" if has_exp_k else (tx1_k.split(".", 1)[0] if tx1_k else "")
                    z0_k = float(rec0_k["s_ka"][s0_k]) * float(rec0_k["f_free"])
                    z1_k = float(rec1_k["s_ka"][s1_k]) * float(rec1_k["f_free"])
                    re0_k = float(rec0_k["s_raw_eff"][s0_k])
                    re1_k = float(rec1_k["s_raw_eff"][s1_k])
                    rt0 = math.pow(2.0, min(4.5, max(0.0, re0_k))) - 1.0
                    rt1 = math.pow(2.0, min(4.5, max(0.0, re1_k))) - 1.0
                    rk0_a, rk1_a = r0_k, r1_k
                    same_bucket = (tb0 == tb1) or (not tb0) or (not tb1)
                    if not same_bucket or max(us0_k, us1_k) > min(ue0_k, ue1_k) + comp_reach_nt_solver:
                        t0_v = (z0_k / (1.0 + z0_k)) if z0_k > 0.0 else 0.0
                        t1_v = (z1_k / (1.0 + z1_k)) if z1_k > 0.0 else 0.0
                        st_2 = max(_surv_floor_kin, min(1.0, 1.0 / (1.0 + max(0.0, rt0 * t0_v + rt1 * t1_v))))
                    else:
                        if (ue0_k, us0_k) > (ue1_k, us1_k):
                            us0_k, ue0_k, z0_k, rt0, re0_k, rk0_a, us1_k, ue1_k, z1_k, rt1, re1_k, rk1_a = (
                                us1_k, ue1_k, z1_k, rt1, re1_k, rk1_a, us0_k, ue0_k, z0_k, rt0, re0_k, rk0_a,
                            )
                        gap_2 = us1_k - ue0_k - 1
                        om_2 = cooperative_boltzmann_factor(gap_2, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                        z01_k = om_2 * z0_k * z1_k
                        inv_z2 = 1.0 / (1.0 + z0_k + z1_k + z01_k)
                        t0_v = (z0_k + z01_k) * inv_z2
                        t1_v = (z1_k + z01_k) * inv_z2
                        kr_2 = rt0 * t0_v + rt1 * t1_v
                        if is_coop_hamiltonian and z01_k > 0.0 and max(_min_clash_sp_solver, 8) <= gap_2 <= 35:
                            cfac_2 = COOP_CATALYTIC_BURST_PROXIMATE if eff_close_site_mode == "proximate_cooperative" else COOP_CATALYTIC_BURST_BOLTZMANN
                            kr_2 += cfac_2 * (rt0 + rt1) * (z01_k * inv_z2)
                        st_2 = max(_surv_floor_kin, min(1.0, 1.0 / (1.0 + max(0.0, kr_2))))
                    if not collect_alloc or (1.0 - st_2) <= 0.0:
                        return st_2, {}
                    dl0_v = t0_v * re0_k if z0_k > 0.0 and t0_v > 0.0 else 0.0
                    dl1_v = t1_v * re1_k if z1_k > 0.0 and t1_v > 0.0 else 0.0
                    dl_tot = dl0_v + dl1_v
                    if dl_tot <= 1e-15:
                        return st_2, {}
                    al_2: dict[str, float] = {}
                    if dl0_v > 0.0:
                        fr0 = dl0_v / dl_tot
                        ft_a0 = max(1e-300, float(active_group_records[rk0_a]["f_tot"]))
                        for mn_a, fm_a in active_group_records[rk0_a]["members"]:
                            al_2[mn_a] = al_2.get(mn_a, 0.0) + fr0 * (fm_a / ft_a0)
                    if dl1_v > 0.0:
                        fr1 = dl1_v / dl_tot
                        ft_a1 = max(1e-300, float(active_group_records[rk1_a]["f_tot"]))
                        for mn_a, fm_a in active_group_records[rk1_a]["members"]:
                            al_2[mn_a] = al_2.get(mn_a, 0.0) + fr1 * (fm_a / ft_a1)
                    return st_2, al_2
            act_k: list[tuple[str, int, int, float, float, int, bool]] = []
            rids_k: list[int] = []
            for js_k in jl_k:
                rid_g, spos_g = g_sites_k[js_k]
                rec_g = active_group_records[rid_g]
                z_k = float(rec_g["s_ka"][spos_g]) * float(rec_g["f_free"])
                if z_k <= 0.0:
                    continue
                _gnm, txm, usm, uem, _stm, _ugm = rec_g["s_meta"][spos_g]
                ug_k = rid_g if (len(rec_g["members"]) > 1 and uem <= 0 and eff_overlap_mode != "independent") else -1
                act_k.append((txm, usm, uem, float(rec_g["s_raw_eff"][spos_g]), z_k, ug_k, True))
                rids_k.append(rid_g)
            if not act_k:
                return 1.0, {}
            st_k, th_k = _ec._eval_subpop_survival_and_thetas_from_activities(
                act_k,
                overlap_mode=eff_overlap_mode,
                steric_gap_nt=eff_steric_gap_nt,
                survival_formula="coupled_steady_state_kinetic",
                close_site_mode=eff_close_site_mode,
                collapse_tx_bucket=has_exp_k,
            )
            alloc_k: dict[str, float] = {}
            if collect_alloc and (1.0 - st_k) > 0.0:
                l_raw_k = 0.0
                c_by_rec: dict[int, float] = {}
                for lk_i, th_v in enumerate(th_k):
                    if th_v > 0.0:
                        dl_v = th_v * act_k[lk_i][3]
                        l_raw_k += dl_v
                        rk_v = rids_k[lk_i]
                        c_by_rec[rk_v] = c_by_rec.get(rk_v, 0.0) + dl_v
                if l_raw_k > 1e-15:
                    for rk_v, dl_rec in c_by_rec.items():
                        frac_r = dl_rec / l_raw_k
                        f_tot_r = max(1e-300, float(active_group_records[rk_v]["f_tot"]))
                        for mn_k, fm_k in active_group_records[rk_v]["members"]:
                            alloc_k[mn_k] = alloc_k.get(mn_k, 0.0) + frac_r * (fm_k / f_tot_r)
            return st_k, alloc_k

        if eff_cal_mode == "baseline_calibrated" and is_baseline_state:
            # Mode K-A (Baseline State A): measured `m_conc_list` and isoform shares ARE already post-miRNA steady state!
            baseline_subpop_cal_out = {}
            for gi_k, gn_k in enumerate(genes):
                m_g_a = m_conc_list[gi_k]
                if m_g_a <= 0.0:
                    kinetic_surv_override_by_gi[gi_k] = 1.0
                    continue
                g_sites_k = site_locs_by_gi.get(gi_k, [])
                has_exp_k = utr_isoform_profiles is not None and gn_k in utr_isoform_profiles
                if has_exp_k and utr_isoform_profiles is not None:
                    iso_list_k = utr_isoform_profiles[gn_k]
                    cal_entries_a: list[dict[str, float]] = []
                    snap_specs_a: list[tuple[float, float, float, list[int]]] = []
                    sum_w_a = 0.0
                    z0_acc = 0.0
                    rep_g_acc: dict[str, float] = {}
                    for iso_e in iso_list_k:
                        w_a = max(0.0, float(iso_e["expressionShare"]))
                        sum_w_a += w_a
                        jl_a = [
                            j_s
                            for j_s, (rid_g, spos_g) in enumerate(g_sites_k)
                            if _ec._isoform_entry_retains_site(
                                iso_e,
                                active_group_records[rid_g]["s_meta"][spos_g][2],
                                active_group_records[rid_g]["s_meta"][spos_g][3],
                                active_group_records[rid_g]["s_meta"][spos_g][1],
                                site_owner_keys=active_group_records[rid_g].get("owner_keys"),
                                all_gene_entries=iso_list_k,
                            )
                        ] if g_sites_k else []
                        s_a, al_a = (
                            _eval_kin_subpop_surv(
                                True,
                                g_sites_k,
                                jl_a,
                                collect_alloc=(w_a > 1e-15 and not (point_prediction_only and skip_isoform_bounds_and_alloc)),
                            )
                            if (w_a > 1e-15 and jl_a)
                            else (1.0, {})
                        )
                        cal_entries_a.append({"weightA": w_a, "survivalA": s_a})
                        z0_acc += (w_a / s_a) if w_a > 0.0 else 0.0
                        snap_specs_a.append((w_a, s_a, m_g_a * (w_a / s_a), jl_a))
                        if w_a > 0.0 and al_a:
                            loss_unrep = (w_a / s_a) * (1.0 - s_a)
                            for mn_a, fr_a in al_a.items():
                                rep_g_acc[mn_a] = rep_g_acc.get(mn_a, 0.0) + loss_unrep * fr_a
                    rem_w_a = max(0.0, 1.0 - sum_w_a)
                    if rem_w_a > 1e-12:
                        z0_acc += rem_w_a
                        snap_specs_a.append((rem_w_a, 1.0, m_g_a * rem_w_a, []))
                    z0_g = max(1.0, z0_acc)
                    baseline_subpop_cal_out[gn_k] = {
                        "mode": "explicit",
                        "z0": z0_g,
                        "entries": cal_entries_a,
                        "remWeightA": rem_w_a,
                    }
                    kinetic_surv_override_by_gi[gi_k] = 1.0 / z0_g
                    if rep_g_acc:
                        kinetic_rep_alloc_by_gi[gi_k] = {mn_a: v_a / z0_g for mn_a, v_a in rep_g_acc.items()}
                    kinetic_subpop_table_snap[gi_k] = (True, z0_g, snap_specs_a)
                else:
                    u_k_list = [float(active_group_records[rid_g]["s_air"][spos_g]) for rid_g, spos_g in g_sites_k]
                    cal_saved_q = (
                        baseline_subpop_calibration_by_gene.get(gn_k)
                        if (only_coupled_snapshot and isinstance(baseline_subpop_calibration_by_gene, dict))
                        else None
                    )
                    if isinstance(cal_saved_q, dict) and cal_saved_q.get("mode") == "quantile" and isinstance(cal_saved_q.get("intervals"), list):
                        z0_q = max(1.0, float(cal_saved_q.get("z0") or 1.0))
                        snap_specs_q_fast: list[tuple[float, float, float, list[int]]] = []
                        for q_lo_s, q_hi_s, s_q_s in cal_saved_q["intervals"]:
                            q_lo_f, q_hi_f, s_q_f = float(q_lo_s), float(q_hi_s), max(1e-12, float(s_q_s))
                            w_q_f = q_hi_f - q_lo_f
                            if w_q_f <= 1e-14:
                                continue
                            jl_q_f = [j_s for j_s, uv in enumerate(u_k_list) if uv >= q_hi_f - 1e-11]
                            snap_specs_q_fast.append((w_q_f, s_q_f, m_g_a * (w_q_f / s_q_f), jl_q_f))
                        kinetic_surv_override_by_gi[gi_k] = 1.0 / z0_q
                        kinetic_subpop_table_snap[gi_k] = (False, z0_q, snap_specs_q_fast)
                    else:
                        bpts = sorted(
                            {0.0, 1.0}
                            | {max(0.0, min(1.0, round(uv, 12))) for uv in u_k_list if uv > 1e-12}
                        )
                        ivs_a: list[list[float]] = []
                        snap_specs_q: list[tuple[float, float, float, list[int]]] = []
                        z0_acc_q = 0.0
                        rep_q_acc: dict[str, float] = {}
                        for q_lo, q_hi in zip(bpts[:-1], bpts[1:]):
                            w_q = q_hi - q_lo
                            if w_q <= 1e-14:
                                continue
                            jl_q = [j_s for j_s, uv in enumerate(u_k_list) if uv >= q_hi - 1e-11]
                            s_q, al_q = _eval_kin_subpop_surv(
                                False,
                                g_sites_k,
                                jl_q,
                                collect_alloc=(bool(jl_q) and not (point_prediction_only and skip_isoform_bounds_and_alloc)),
                            )
                            ivs_a.append([q_lo, q_hi, s_q])
                            z0_acc_q += w_q / s_q
                            snap_specs_q.append((w_q, s_q, m_g_a * (w_q / s_q), jl_q))
                            if al_q:
                                loss_uq = (w_q / s_q) * (1.0 - s_q)
                                for mn_q, fr_q in al_q.items():
                                    rep_q_acc[mn_q] = rep_q_acc.get(mn_q, 0.0) + loss_uq * fr_q
                        z0_q = max(1.0, z0_acc_q)
                        baseline_subpop_cal_out[gn_k] = {
                            "mode": "quantile",
                            "z0": z0_q,
                            "intervals": ivs_a,
                        }
                        kinetic_surv_override_by_gi[gi_k] = 1.0 / z0_q
                        if rep_q_acc:
                            kinetic_rep_alloc_by_gi[gi_k] = {mn_q: v_q / z0_q for mn_q, v_q in rep_q_acc.items()}
                        kinetic_subpop_table_snap[gi_k] = (False, z0_q, snap_specs_q)
            mrna_steady_state_max_residual = 0.0 if mrna_steady_state_applicable else "not_applicable"
            mrna_steady_state_converged = True if mrna_steady_state_applicable else "not_applicable"
        else:
            # Mode K-B (calibrated State B) or Mode K-U (`unrepressed_input` / standalone call)
            use_base_cal = (
                eff_cal_mode == "baseline_calibrated"
                and baseline_subpop_calibration_by_gene is not None
            )
            kin_specs_by_gi: dict[int, tuple[bool, float, list[tuple[float, float, float, list[int]]]]] = {}
            for gi_k, gn_k in enumerate(genes):
                m_g_0 = m_conc_list[gi_k]
                if m_g_0 <= 0.0:
                    kinetic_surv_override_by_gi[gi_k] = 1.0
                    continue
                g_sites_k = site_locs_by_gi.get(gi_k, [])
                has_exp_k = utr_isoform_profiles is not None and gn_k in utr_isoform_profiles
                cal_g = baseline_subpop_calibration_by_gene.get(gn_k) if use_base_cal and baseline_subpop_calibration_by_gene else None
                if has_exp_k and utr_isoform_profiles is not None:
                    iso_list_k = utr_isoform_profiles[gn_k]
                    cal_ents = (
                        cal_g.get("entries")
                        if (cal_g and cal_g.get("mode") == "explicit" and len(cal_g.get("entries") or []) == len(iso_list_k))
                        else None
                    )
                    specs_b: list[tuple[float, float, float, list[int]]] = []
                    sum_w_b = 0.0
                    z0_b = 0.0
                    for idx_iso, iso_e in enumerate(iso_list_k):
                        w_b = max(0.0, float(iso_e["expressionShare"]))
                        sum_w_b += w_b
                        s_ref_b = float(cal_ents[idx_iso]["survivalA"]) if cal_ents is not None else 1.0
                        jl_b = [
                            j_s
                            for j_s, (rid_g, spos_g) in enumerate(g_sites_k)
                            if _ec._isoform_entry_retains_site(
                                iso_e,
                                active_group_records[rid_g]["s_meta"][spos_g][2],
                                active_group_records[rid_g]["s_meta"][spos_g][3],
                                active_group_records[rid_g]["s_meta"][spos_g][1],
                                site_owner_keys=active_group_records[rid_g].get("owner_keys"),
                                all_gene_entries=iso_list_k,
                            )
                        ] if g_sites_k else []
                        c_unrep_b = m_g_0 * (w_b / s_ref_b) if w_b > 0.0 else 0.0
                        z0_b += (w_b / s_ref_b) if w_b > 0.0 else 0.0
                        specs_b.append((w_b, s_ref_b, c_unrep_b, jl_b))
                    rem_w_b = max(0.0, 1.0 - sum_w_b)
                    if rem_w_b > 1e-12:
                        z0_b += rem_w_b
                        specs_b.append((rem_w_b, 1.0, m_g_0 * rem_w_b, []))
                    z0_eff = float(cal_g["z0"]) if (cal_ents is not None and cal_g and "z0" in cal_g) else max(1.0, z0_b)
                    kin_specs_by_gi[gi_k] = (True, z0_eff, specs_b)
                else:
                    u_b_list = [float(active_group_records[rid_g]["s_air"][spos_g]) for rid_g, spos_g in g_sites_k]
                    cal_ivs = (cal_g.get("intervals") or [[0.0, 1.0, 1.0]]) if (cal_g and cal_g.get("mode") == "quantile") else None
                    pt_set = {0.0, 1.0} | {max(0.0, min(1.0, round(uv, 12))) for uv in u_b_list if uv > 1e-12}
                    if cal_ivs is not None:
                        for iv_c in cal_ivs:
                            pt_set.add(max(0.0, min(1.0, round(float(iv_c[0]), 12))))
                            pt_set.add(max(0.0, min(1.0, round(float(iv_c[1]), 12))))
                    bpts_b = sorted(pt_set)
                    specs_qb: list[tuple[float, float, float, list[int]]] = []
                    z0_qb = 0.0
                    for q_lo, q_hi in zip(bpts_b[:-1], bpts_b[1:]):
                        w_q = q_hi - q_lo
                        if w_q <= 1e-14:
                            continue
                        s_ref_q = 1.0
                        if cal_ivs is not None:
                            q_mid = 0.5 * (q_lo + q_hi)
                            for iv_c in cal_ivs:
                                if float(iv_c[0]) - 1e-12 <= q_mid <= float(iv_c[1]) + 1e-12:
                                    s_ref_q = float(iv_c[2])
                                    break
                        jl_qb = [j_s for j_s, uv in enumerate(u_b_list) if uv >= q_hi - 1e-11]
                        c_unrep_q = m_g_0 * (w_q / s_ref_q)
                        z0_qb += w_q / s_ref_q
                        specs_qb.append((w_q, s_ref_q, c_unrep_q, jl_qb))
                    z0_q_eff = float(cal_g["z0"]) if (cal_ivs is not None and cal_g and "z0" in cal_g) else max(1.0, z0_qb)
                    kin_specs_by_gi[gi_k] = (False, z0_q_eff, specs_qb)

            kinetic_subpop_table_snap = kin_specs_by_gi

            _spec_vidx_map: dict[tuple[int, int], int] = {}
            _m_var_eq_fin_saved: list[float] | None = None
            if use_target_dep and active_group_records:
                # Flatten active-site-bearing isoform subpopulations across expressed genes for Anderson AA(5) root-finding
                var_subpops: list[tuple[int, bool, float, list[int], set[int]]] = []
                var_indices_by_gi: dict[int, list[int]] = {}
                const_mass_by_gi = [0.0] * len(genes)
                m_var_cur: list[float] = []
                for gi_k, (has_exp_k, _z0_k, specs_b) in kin_specs_by_gi.items():
                    g_sites_k = site_locs_by_gi.get(gi_k, [])
                    for idx_sp_b, (w_b, s_ref_b, c_unrep_b, jl_b) in enumerate(specs_b):
                        if c_unrep_b <= 0.0:
                            continue
                        if not jl_b:
                            const_mass_by_gi[gi_k] += c_unrep_b
                        else:
                            v_idx = len(var_subpops)
                            _spec_vidx_map[(gi_k, idx_sp_b)] = v_idx
                            var_subpops.append((gi_k, has_exp_k, c_unrep_b, jl_b, set(jl_b)))
                            var_indices_by_gi.setdefault(gi_k, []).append(v_idx)
                            if use_base_cal:
                                m_var_cur.append(m_conc_list[gi_k] * w_b)
                            else:
                                s_init_v, _ = _eval_kin_subpop_surv(has_exp_k, g_sites_k, jl_b, collect_alloc=False)
                                m_var_cur.append(c_unrep_b * s_init_v)

                # Precompute component entry -> `j_s` mapping on each gene `gi`
                comp_entry_j_list: list[list[int]] = []
                for comp in coupled_components:
                    gi_cp = int(comp["gi"])
                    if gi_cp >= 0:
                        jmap_cp = site_j_lookup_by_gi.get(gi_cp, {})
                        comp_entry_j_list.append([jmap_cp.get((rid_e, spos_e), -1) for _us, _ue, rid_e, spos_e in comp["entries"]])
                    else:
                        comp_entry_j_list.append([])

                _compiled_var_plans: list[tuple[float, tuple[Any, ...], tuple[Any, ...], tuple[Any, ...]] | None] = []
                if eff_overlap_mode == "competitive":
                    _cfac_kin = (
                        (
                            COOP_CATALYTIC_BURST_PROXIMATE
                            if eff_close_site_mode == "proximate_cooperative"
                            else COOP_CATALYTIC_BURST_BOLTZMANN
                        )
                        if is_coop_hamiltonian
                        else 0.0
                    )
                    _min_coop_g = max(_min_clash_sp_solver, 8)
                    for _gi_v, _hexp_v, _cunr_v, _jl_v, _jset_v in var_subpops:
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
                            _tb_p = "" if _hexp_v else (_tx_p.split(".", 1)[0] if _tx_p else "")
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
                        _compiled_var_plans.append((_cunr_v, tuple(_unc_l), tuple(_pair_l), tuple(_multi_l)))
                else:
                    _compiled_var_plans = [None] * len(var_subpops)

                _vp_none_indices: list[int] = [
                    _vi_n for _vi_n, _pl_n in enumerate(_compiled_var_plans) if _pl_n is None
                ]
                _vp_unc_arrays: tuple[Any, Any, Any, Any] | None = None
                _vp_pair_arrays: tuple[Any, Any, Any, Any, Any, Any, Any, Any, Any] | None = None
                _vp_tri_arrays: tuple[Any, ...] | None = None
                _vp_qua_arrays: tuple[Any, ...] | None = None
                _vp_multi_items: list[tuple[int, Any, Any, Any]] = []
                _vp_cunr_np: Any = None
                if HAS_NUMPY and len(_compiled_var_plans) > len(_vp_none_indices):
                    _vp_cunr_np = np.asarray(
                        [(p[0] if p is not None else 0.0) for p in _compiled_var_plans], dtype=np.float64
                    )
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
                    _cfac_t3 = (
                        (
                            COOP_CATALYTIC_BURST_PROXIMATE
                            if eff_close_site_mode == "proximate_cooperative"
                            else COOP_CATALYTIC_BURST_BOLTZMANN
                        )
                        if is_coop_hamiltonian
                        else 0.0
                    )
                    _min_g_t3 = max(eff_clash_gap_nt, 8)
                    for _vi_p, _pl_p in enumerate(_compiled_var_plans):
                        if _pl_p is None:
                            continue
                        for _ru, _kau, _rtu in _pl_p[1]:
                            _u_vi.append(_vi_p)
                            _u_r.append(_ru)
                            _u_ka.append(_kau)
                            _u_rt.append(_rtu)
                        for _r0, _ka0, _rt0, _r1, _ka1, _rt1, _omp, _bwp in _pl_p[2]:
                            _p_vi.append(_vi_p)
                            _p_r0.append(_r0)
                            _p_ka0.append(_ka0)
                            _p_rt0.append(_rt0)
                            _p_r1.append(_r1)
                            _p_ka1.append(_ka1)
                            _p_rt1.append(_rt1)
                            _p_om.append(_omp)
                            _p_bw.append(_bwp)
                        for _spc, _tpc, _specsc in _pl_p[3]:
                            if (
                                len(_spc) == 3
                                and 0 < _spc[0][1] <= _spc[1][1] <= _spc[2][1]
                                and _spc[0][0] <= _spc[0][1]
                                and _spc[1][0] <= _spc[1][1]
                                and _spc[2][0] <= _spc[2][1]
                            ):
                                (_s0t, _e0t), (_s1t, _e1t), (_s2t, _e2t) = _spc
                                _g01 = _s1t - _e0t - 1
                                _g12 = _s2t - _e1t - 1
                                _g02 = _s2t - _e0t - 1
                                _om01 = cooperative_boltzmann_factor(_g01, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                                _om12 = cooperative_boltzmann_factor(_g12, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                                _om02 = cooperative_boltzmann_factor(_g02, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                                (_tr0, _tk0, _trt0), (_tr1, _tk1, _trt1), (_tr2, _tk2, _trt2) = _specsc
                                _t3_vi.append(_vi_p)
                                _t3_r0.append(_tr0); _t3_ka0.append(_tk0); _t3_rt0.append(_trt0)
                                _t3_r1.append(_tr1); _t3_ka1.append(_tk1); _t3_rt1.append(_trt1)
                                _t3_r2.append(_tr2); _t3_ka2.append(_tk2); _t3_rt2.append(_trt2)
                                _t3_om01.append(_om01); _t3_om12.append(_om12); _t3_om02.append(_om02)
                                _t3_bw01.append((_cfac_t3 * (_trt0 + _trt1)) if (is_coop_hamiltonian and _om01 > 0.0 and _min_g_t3 <= _g01 <= 35) else 0.0)
                                _t3_bw12.append((_cfac_t3 * (_trt1 + _trt2)) if (is_coop_hamiltonian and _om12 > 0.0 and _min_g_t3 <= _g12 <= 35) else 0.0)
                                _t3_bw02.append((_cfac_t3 * (_trt0 + _trt2)) if (is_coop_hamiltonian and _om02 > 0.0 and _min_g_t3 <= _g02 <= 35) else 0.0)
                            elif (
                                len(_spc) == 4
                                and 0 < _spc[0][1] <= _spc[1][1] <= _spc[2][1] <= _spc[3][1]
                                and all(0 < _spc[iq][0] <= _spc[iq][1] for iq in range(4))
                            ):
                                _q4_vi.append(_vi_p)
                                for iq in range(4):
                                    _q4_r[iq].append(_specsc[iq][0])
                                    _q4_ka[iq].append(_specsc[iq][1])
                                    _q4_rt[iq].append(_specsc[iq][2])
                                for iaq in range(4):
                                    for ibq in range(iaq + 1, 4):
                                        _gab = _spc[ibq][0] - _spc[iaq][1] - 1
                                        _omab = cooperative_boltzmann_factor(_gab, steric_gap_nt=eff_clash_gap_nt, close_site_mode=eff_close_site_mode)
                                        _q4_om[(iaq, ibq)].append(_omab)
                                        _q4_bw[(iaq, ibq)].append(
                                            (_cfac_t3 * (_specsc[iaq][2] + _specsc[ibq][2]))
                                            if (is_coop_hamiltonian and _omab > 0.0 and _min_g_t3 <= _gab <= 35)
                                            else 0.0
                                        )
                            else:
                                _vp_multi_items.append((_vi_p, _spc, _tpc, _specsc))
                    if _u_vi:
                        _vp_unc_arrays = (
                            np.asarray(_u_vi, dtype=np.intp),
                            np.asarray(_u_r, dtype=np.intp),
                            np.asarray(_u_ka, dtype=np.float64),
                            np.asarray(_u_rt, dtype=np.float64),
                        )
                    if _p_vi:
                        _vp_pair_arrays = (
                            np.asarray(_p_vi, dtype=np.intp),
                            np.asarray(_p_r0, dtype=np.intp),
                            np.asarray(_p_ka0, dtype=np.float64),
                            np.asarray(_p_rt0, dtype=np.float64),
                            np.asarray(_p_r1, dtype=np.intp),
                            np.asarray(_p_ka1, dtype=np.float64),
                            np.asarray(_p_rt1, dtype=np.float64),
                            np.asarray(_p_om, dtype=np.float64),
                            np.asarray(_p_bw, dtype=np.float64),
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

                def _eval_eq_var_masses_at_current_f() -> list[float]:
                    f_by_r = [float(r["f_free"]) for r in active_group_records]
                    cfac_m = (
                        (
                            COOP_CATALYTIC_BURST_PROXIMATE
                            if eff_close_site_mode == "proximate_cooperative"
                            else COOP_CATALYTIC_BURST_BOLTZMANN
                        )
                        if is_coop_hamiltonian
                        else 0.0
                    )
                    if HAS_NUMPY and _vp_cunr_np is not None:
                        n_vp = len(var_subpops)
                        f_np_r = np.asarray(f_by_r, dtype=np.float64)
                        k_risc_np = np.zeros(n_vp, dtype=np.float64)
                        if _vp_unc_arrays is not None:
                            uvi, ur, uka, urt = _vp_unc_arrays
                            zu = np.maximum(0.0, uka * f_np_r[ur])
                            k_risc_np += np.bincount(uvi, weights=urt * (zu / (1.0 + zu)), minlength=n_vp)
                        if _vp_pair_arrays is not None:
                            pvi, pr0, pka0, prt0, pr1, pka1, prt1, pom, pbw = _vp_pair_arrays
                            z0_p = pka0 * f_np_r[pr0]
                            z1_p = pka1 * f_np_r[pr1]
                            z01_p = pom * z0_p * z1_p
                            inv_zp = 1.0 / (1.0 + z0_p + z1_p + z01_p)
                            pair_w = (
                                prt0 * (z0_p + z01_p)
                                + prt1 * (z1_p + z01_p)
                                + np.where((pbw > 0.0) & (z01_p > 0.0), pbw * z01_p, 0.0)
                            ) * inv_zp
                            k_risc_np += np.bincount(pvi, weights=pair_w, minlength=n_vp)
                        if _vp_tri_arrays is not None:
                            (
                                tvi,
                                tr0, tka0, trt0,
                                tr1, tka1, trt1,
                                tr2, tka2, trt2,
                                tom01, tom12, tom02,
                                tbw01, tbw12, tbw02,
                            ) = _vp_tri_arrays
                            tz0 = tka0 * f_np_r[tr0]
                            tz1 = tka1 * f_np_r[tr1]
                            tz2 = tka2 * f_np_r[tr2]
                            tt01 = tom01 * tz0 * tz1
                            tt12 = tom12 * tz1 * tz2
                            tt02 = tom02 * tz0 * tz2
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
                            k_risc_np += np.bincount(tvi, weights=tri_w, minlength=n_vp)
                        if _vp_qua_arrays is not None:
                            qvi, qr, qka, qrt, qom, qbw = _vp_qua_arrays
                            qz0 = qka[0] * f_np_r[qr[0]]
                            qz1 = qka[1] * f_np_r[qr[1]]
                            qz2 = qka[2] * f_np_r[qr[2]]
                            qz3 = qka[3] * f_np_r[qr[3]]
                            qom01, qom02, qom03 = qom[(0, 1)], qom[(0, 2)], qom[(0, 3)]
                            qom12, qom13, qom23 = qom[(1, 2)], qom[(1, 3)], qom[(2, 3)]
                            qt01 = qom01 * qz0 * qz1
                            qt02 = qom02 * qz0 * qz2
                            qt03 = qom03 * qz0 * qz3
                            qt12 = qom12 * qz1 * qz2
                            qt13 = qom13 * qz1 * qz3
                            qt23 = qom23 * qz2 * qz3
                            qt012 = (qom01 * qom12) * qz0 * qz1 * qz2
                            qt013 = (qom01 * qom13) * qz0 * qz1 * qz3
                            qt023 = (qom02 * qom23) * qz0 * qz2 * qz3
                            qt123 = (qom12 * qom23) * qz1 * qz2 * qz3
                            qt0123 = (qom01 * qom12 * qom23) * qz0 * qz1 * qz2 * qz3
                            inv_zq4 = 1.0 / (
                                1.0 + qz0 + qz1 + qz2 + qz3
                                + qt01 + qt02 + qt03 + qt12 + qt13 + qt23
                                + qt012 + qt013 + qt023 + qt123 + qt0123
                            )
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
                            k_risc_np += np.bincount(qvi, weights=qua_w, minlength=n_vp)
                        for v_im, sp_c, tp_c, specs_c in _vp_multi_items:
                            z_c = [ka_s * f_by_r[r_s] for r_s, ka_s, _rt_s in specs_c]
                            _lnz, th_c, _cov, adj_c = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                                sp_c,
                                z_c,
                                steric_gap_nt=eff_steric_gap_nt,
                                close_site_mode=eff_close_site_mode,
                                compute_cov=False,
                                compute_adjacent_pairs=is_coop_hamiltonian,
                                precompiled_topology=tp_c,
                            )
                            km_add = 0.0
                            for loc_i, th_v in enumerate(th_c):
                                if th_v > 0.0:
                                    km_add += specs_c[loc_i][2] * th_v
                            if cfac_m > 0.0 and adj_c:
                                for (qa, rb), p_ab in adj_c.items():
                                    if p_ab > 0.0:
                                        km_add += cfac_m * (specs_c[qa][2] + specs_c[rb][2]) * p_ab
                            k_risc_np[v_im] += km_add
                        sv_np = np.clip(1.0 / (1.0 + np.maximum(0.0, k_risc_np)), _surv_floor_kin, 1.0)
                        out_np_l = (_vp_cunr_np * sv_np).tolist()
                        for _vi_n in _vp_none_indices:
                            gi_v, hexp_v, cunr_v, jl_v, _jset_v = var_subpops[_vi_n]
                            sv_v, _ = _eval_kin_subpop_surv(hexp_v, site_locs_by_gi[gi_v], jl_v, collect_alloc=False)
                            out_np_l[_vi_n] = cunr_v * sv_v
                        return out_np_l
                    out_eq = [0.0] * len(var_subpops)
                    for v_i, plan_v in enumerate(_compiled_var_plans):
                        if plan_v is None:
                            gi_v, hexp_v, cunr_v, jl_v, _jset_v = var_subpops[v_i]
                            sv_v, _ = _eval_kin_subpop_surv(hexp_v, site_locs_by_gi[gi_v], jl_v, collect_alloc=False)
                            out_eq[v_i] = cunr_v * sv_v
                            continue
                        cunr_p, unc_t, pair_t, multi_t = plan_v
                        k_risc = 0.0
                        for r_u, ka_u, rt_u in unc_t:
                            z_u = ka_u * f_by_r[r_u]
                            if z_u > 0.0:
                                k_risc += rt_u * (z_u / (1.0 + z_u))
                        for r0, ka0, rt0, r1, ka1, rt1, om_p, bw_p in pair_t:
                            z0 = ka0 * f_by_r[r0]
                            z1 = ka1 * f_by_r[r1]
                            z01 = om_p * z0 * z1
                            inv_z = 1.0 / (1.0 + z0 + z1 + z01)
                            k_risc += rt0 * ((z0 + z01) * inv_z) + rt1 * ((z1 + z01) * inv_z)
                            if bw_p > 0.0 and z01 > 0.0:
                                k_risc += bw_p * (z01 * inv_z)
                        for sp_c, tp_c, specs_c in multi_t:
                            z_c = [ka_s * f_by_r[r_s] for r_s, ka_s, _rt_s in specs_c]
                            _lnz, th_c, _cov, adj_c = eval_cooperative_transfer_matrix_with_adjacent_pairs(
                                sp_c,
                                z_c,
                                steric_gap_nt=eff_steric_gap_nt,
                                close_site_mode=eff_close_site_mode,
                                compute_cov=False,
                                compute_adjacent_pairs=is_coop_hamiltonian,
                                precompiled_topology=tp_c,
                            )
                            for loc_i, th_v in enumerate(th_c):
                                if th_v > 0.0:
                                    k_risc += specs_c[loc_i][2] * th_v
                            if cfac_m > 0.0 and adj_c:
                                for (qa, rb), p_ab in adj_c.items():
                                    if p_ab > 0.0:
                                        k_risc += cfac_m * (specs_c[qa][2] + specs_c[rb][2]) * p_ab
                        sv_fast = max(_surv_floor_kin, min(1.0, 1.0 / (1.0 + max(0.0, k_risc))))
                        out_eq[v_i] = cunr_p * sv_fast
                    return out_eq

                subpop_static_cache: dict[tuple[int, tuple[int, ...]], dict[str, Any]] = {}
                _cached_batched_k_plan: dict[str, Any] | None = _warm_batched_plan
                _cached_h_inv_k: Any = _warm_h_inv
                _cached_h_nck: int = _warm_h_nck
                single_full_gene_set: set[int] = {
                    gi_sf
                    for gi_sf, v_list_sf in var_indices_by_gi.items()
                    if len(v_list_sf) == 1
                    and const_mass_by_gi[gi_sf] == 0.0
                    and len(var_subpops[v_list_sf[0]][4]) == len(site_locs_by_gi.get(gi_sf, ()))
                }
                multi_subpop_genes: list[int] = [
                    gi_ms for gi_ms in site_locs_by_gi if gi_ms not in single_full_gene_set
                ]
                zero_site_kin_genes: list[int] = [
                    gi_z for gi_z in kin_specs_by_gi if gi_z not in site_locs_by_gi
                ]
                if HAS_NUMPY:
                    for _rec_p in active_group_records:
                        if "_s_gi_np" not in _rec_p:
                            _sgi_arr = np.asarray(_rec_p["s_gi"], dtype=np.int32)
                            _rec_p["_s_gi_np"] = _sgi_arr
                            _rec_p["_s_gi_clip_np"] = np.maximum(0, _sgi_arr)
                            if _rec_p["coupled_refs"]:
                                _crefs_s = _rec_p["coupled_refs"]
                                _rec_p["_unc_mask_np"] = np.asarray(
                                    [sp_i not in _crefs_s for sp_i in range(len(_rec_p["s_ka"]))],
                                    dtype=bool,
                                )
                            _ms_pos: list[int] = []
                            _ms_keys: list[tuple[int, int]] = []
                            _rid_p = int(_rec_p["rec_id"])
                            for _idx_p, _gi_p in enumerate(_rec_p["s_gi"]):
                                if _gi_p >= 0 and _gi_p not in single_full_gene_set:
                                    _ms_pos.append(_idx_p)
                                    _ms_keys.append((_rid_p, _idx_p))
                            _rec_p["_ms_pos_np"] = np.asarray(_ms_pos, dtype=np.int32) if _ms_pos else None
                            _rec_p["_ms_keys"] = tuple(_ms_keys)

                _sf_gi_vi: list[tuple[int, int]] = [
                    (gi_sf, var_indices_by_gi[gi_sf][0]) for gi_sf in single_full_gene_set
                ]
                _multi_gene_specs: list[tuple[int, tuple[int, ...], tuple[tuple[tuple[int, int], tuple[int, ...]], ...]]] = []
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
                    _s_g_l: list[tuple[tuple[int, int], tuple[int, ...]]] = []
                    for _js, _rs_p in enumerate(site_locs_by_gi[_gi_m]):
                        _vis_for_s = tuple(_vi for _vi in _v_g if _js in var_subpops[_vi][4])
                        _s_g_l.append((_rs_p, _vis_for_s))
                        if _rs_p not in _rs_to_smslot:
                            _sl_id = len(_rs_to_smslot)
                            _rs_to_smslot[_rs_p] = _sl_id
                            for _vi_s in _vis_for_s:
                                _sm_slot_flat_l.append(_sl_id)
                                _sm_vi_flat_l.append(_vi_s)
                    _multi_gene_specs.append((_gi_m, _v_g, tuple(_s_g_l)))
                _n_sm_slots = len(_rs_to_smslot)
                _n_mg_genes = len(multi_subpop_genes)
                if HAS_NUMPY:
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
                            _rec_p["_ms_slot_np"] = np.asarray(
                                [_rs_to_smslot.get(k_ms, -1) for k_ms in _rec_p["_ms_keys"]], dtype=np.intp
                            )
                else:
                    _sf_gi_np = _sf_vi_np = _zs_gi_np = _zs_const_np = _mg_gi_np = _mg_const_np = _mg_pos_np = _mg_vi_np = _sm_slot_np = _sm_vi_np = None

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
                            _jset_c = var_subpops[_vi_c][4]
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
                                    "pred_idx": _ec._build_subpop_pred_idx(
                                        _ents_cp_p, _idx_l, eff_overlap_mode, steric_gap_nt=eff_clash_gap_nt
                                    ),
                                    "spans": _spans_sp,
                                    "tm_topo": (
                                        compile_transfer_matrix_topology(
                                            _spans_sp,
                                            eff_clash_gap_nt,
                                            eff_close_site_mode in COOPERATIVE_CLOSE_SITE_MODES,
                                        )
                                        if _comp_p.get("use_coop_tm") and len(_spans_sp) >= 3
                                        else None
                                    ),
                                    "z_sub": [0.0] * len(_idx_l),
                                    "weight": 0.0,
                                }
                                subpop_static_cache[_sc_k] = _csp
                            _compiled_ret_specs.append((_tup_e, tuple(_grouped_vis_by_ret[_tup_e]), _csp))
                        _multi_subpop_comp_specs.append(
                            (_cid_p, _comp_p, _gi_cp_p, _ents_rs_p, _ents_slots_p, tuple(_compiled_ret_specs))
                        )

                _base_tot_m_cds_const = max(1e-12, math.fsum(m_conc_list))

                def _apply_var_masses_and_re_solve(
                    m_var_in: list[float],
                    inner_tol: float = 1e-14,
                    *,
                    refresh_thetas: bool = False,
                ) -> None:
                    nonlocal solver_steps_total, coupled_outer_iterations, _cached_batched_k_plan, _cached_h_inv_k, _cached_h_nck
                    # Compute per-gene total steady-state mass & per-site carrier concentration `mol_site(rid, spos)`
                    site_mol_by_rid_spos: dict[tuple[int, int], float] = {}
                    sm_vals_np: Any = None
                    if HAS_NUMPY:
                        mv_np = np.asarray(m_var_in, dtype=np.float64)
                        m_ss_np = np.asarray(m_conc_ss_by_gi, dtype=np.float64)
                        if _sf_gi_np is not None and _sf_vi_np is not None:
                            m_ss_np[_sf_gi_np] = mv_np[_sf_vi_np]
                        if _zs_gi_np is not None and _zs_const_np is not None:
                            m_ss_np[_zs_gi_np] = _zs_const_np
                        if _mg_gi_np is not None and _mg_const_np is not None:
                            mg_add = (
                                np.bincount(_mg_pos_np, weights=mv_np[_mg_vi_np], minlength=_n_mg_genes)
                                if (_mg_pos_np is not None and _mg_vi_np is not None)
                                else 0.0
                            )
                            m_ss_np[_mg_gi_np] = _mg_const_np + mg_add
                        m_conc_ss_by_gi[:] = m_ss_np.tolist()
                        if _n_sm_slots > 0:
                            sm_vals_np = (
                                np.bincount(_sm_slot_np, weights=mv_np[_sm_vi_np], minlength=_n_sm_slots)
                                if (_sm_slot_np is not None and _sm_vi_np is not None)
                                else np.zeros(_n_sm_slots, dtype=np.float64)
                            )
                        else:
                            sm_vals_np = np.empty(0, dtype=np.float64)
                        sm_vals_list = sm_vals_np.tolist()
                    else:
                        m_ss_np = None
                        sm_vals_list = []
                        for gi_sf, vi_sf in _sf_gi_vi:
                            m_conc_ss_by_gi[gi_sf] = m_var_in[vi_sf]
                        for gi_k, v_idxs_g, site_vis_g in _multi_gene_specs:
                            m_tot_g = const_mass_by_gi[gi_k] + math.fsum(m_var_in[vi] for vi in v_idxs_g)
                            m_conc_ss_by_gi[gi_k] = m_tot_g
                            for rs_pair, vis_s in site_vis_g:
                                site_mol_by_rid_spos[rs_pair] = math.fsum(m_var_in[vi] for vi in vis_s)
                        for gi_z in zero_site_kin_genes:
                            m_conc_ss_by_gi[gi_z] = const_mass_by_gi[gi_z]

                    for comp_sf, gi_sf, vi_sf in _single_full_comp_specs:
                        m_tot_sf = m_conc_ss_by_gi[gi_sf]
                        comp_sf["m_conc"] = m_tot_sf if m_tot_sf > 1e-300 else 1e-300
                        comp_sf["subpops"][0]["weight"] = 1.0 if m_var_in[vi_sf] > 0.0 else 0.0

                    for cid_u, comp, gi_cp, ents_rs_cp, ents_slots_cp, compiled_rets in _multi_subpop_comp_specs:
                        m_tot_cp = m_conc_ss_by_gi[gi_cp]
                        if m_tot_cp <= 1e-300:
                            m_tot_cp = 1e-300
                        comp["m_conc"] = m_tot_cp
                        inv_m_cp = 1.0 / m_tot_cp
                        if HAS_NUMPY and sm_vals_list:
                            comp["u_air"] = [
                                (sm_vals_list[sl_i] * inv_m_cp if sl_i >= 0 else 0.0)
                                for sl_i in ents_slots_cp
                            ]
                        else:
                            comp["u_air"] = [
                                site_mol_by_rid_spos.get(rs_e, 0.0) * inv_m_cp
                                for rs_e in ents_rs_cp
                            ]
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
                            comp["subpops"] = [
                                {
                                    "weight": 0.0,
                                    "indices": idxs_0,
                                    "local_pos": {r_i: r_i for r_i in idxs_0},
                                    "pred_idx": comp["pred_idx"],
                                    "z_sub": [0.0] * len(ents_cp),
                                }
                            ]

                    cur_tot_m_cds = float(np.sum(m_ss_np)) if (HAS_NUMPY and m_ss_np is not None) else math.fsum(m_conc_ss_by_gi)
                    cds_scale_cur = cur_tot_m_cds / _base_tot_m_cds_const
                    coupled_recs_k: list[dict[str, Any]] = []
                    for rec in active_group_records:
                        rid_r = int(rec["rec_id"])
                        cds_b_m = float(rec.get("cds_base_mol") or 0.0) * cds_scale_cur
                        sp_b_m = float(rec.get("sponge_base_mol") or 0.0) * cds_scale_cur
                        if HAS_NUMPY and m_ss_np is not None and "_s_gi_np" in rec:
                            sgi_arr = rec["_s_gi_np"]
                            if len(sgi_arr) > 0:
                                mol_arr = np.where(
                                    sgi_arr >= 0,
                                    m_ss_np[rec["_s_gi_clip_np"]],
                                    np.where(sgi_arr == -2, cds_b_m, np.where(sgi_arr == -3, sp_b_m, bg_sink_cap)),
                                )
                                ms_pos_arr = rec.get("_ms_pos_np")
                                if ms_pos_arr is not None and sm_vals_np is not None:
                                    ms_slot_arr = rec["_ms_slot_np"]
                                    mol_arr[ms_pos_arr] = np.where(ms_slot_arr >= 0, sm_vals_np[np.maximum(0, ms_slot_arr)], 0.0)
                            else:
                                mol_arr = np.empty(0, dtype=np.float64)
                            rec["mol_site"] = mol_arr
                            if float(rec["f_tot"]) <= 0.0:
                                rec["f_free"] = 0.0
                            elif not rec["coupled_refs"]:
                                f_sol, stp = _solve_1d_langmuir_free_guide(
                                    mol_arr, rec["ka_arr"], float(rec["f_tot"]), x_init=float(rec["f_free"])
                                )
                                solver_steps_total += stp
                                rec["f_free"] = f_sol
                            else:
                                unc_arr = mol_arr[rec["_unc_mask_np"]]
                                rec["unc_mol_np"] = unc_arr
                                coupled_recs_k.append(rec)
                        else:
                            s_mol_new = [
                                (
                                    (
                                        m_conc_ss_by_gi[rec["s_gi"][i]]
                                        if rec["s_gi"][i] in single_full_gene_set
                                        else site_mol_by_rid_spos.get((rid_r, i), 0.0)
                                    )
                                    if rec["s_gi"][i] >= 0
                                    else (
                                        cds_b_m
                                        if rec["s_gi"][i] == -2
                                        else (sp_b_m if rec["s_gi"][i] == -3 else bg_sink_cap)
                                    )
                                )
                                for i in range(len(rec["s_gi"]))
                            ]
                            rec["s_mol"] = s_mol_new
                            rec["mol_site"] = s_mol_new
                            if float(rec["f_tot"]) <= 0.0:
                                rec["f_free"] = 0.0
                            elif not rec["coupled_refs"]:
                                f_sol, stp = _solve_1d_langmuir_free_guide(
                                    rec["mol_site"], rec["ka_arr"], float(rec["f_tot"]), x_init=float(rec["f_free"])
                                )
                                solver_steps_total += stp
                                rec["f_free"] = f_sol
                            else:
                                c_refs_p = rec["coupled_refs"]
                                unc_m_l = [s_mol_new[sp_i] for sp_i in range(len(rec["s_ka"])) if sp_i not in c_refs_p]
                                rec["unc_mol_list"] = unc_m_l
                                coupled_recs_k.append(rec)

                    if coupled_recs_k:
                        n_ck = len(coupled_recs_k)
                        rid_to_ck = {int(r["rec_id"]): ic for ic, r in enumerate(coupled_recs_k)}
                        f_tots_k = [float(r["f_tot"]) for r in coupled_recs_k]
                        u_maxs_k = [math.log(max(1e-300, ft)) for ft in f_tots_k]
                        u_ck = [
                            min(u_maxs_k[i], math.log(max(1e-300, float(coupled_recs_k[i]["f_free"]))))
                            for i in range(n_ck)
                        ]
                        if HAS_NUMPY:
                            if not update_batched_coop_newton_plan_masses(
                                _cached_batched_k_plan,
                                coupled_recs_k,
                                coupled_components,
                                active_group_records,
                            ):
                                _cached_batched_k_plan = compile_batched_coop_newton_plan(
                                    coupled_recs_k,
                                    coupled_components,
                                    active_group_records,
                                    steric_gap_nt=eff_steric_gap_nt,
                                    close_site_mode=eff_close_site_mode,
                                )
                            batched_k_plan = _cached_batched_k_plan
                        else:
                            batched_k_plan = None
                        prev_gnorm_k: float | None = None
                        force_hess_k = bool(_cached_h_inv_k is None or _cached_h_nck != n_ck)
                        chord_streak_k = 0
                        for _nwk in range(45):
                            _ec.check_cooperative_cancel()
                            coupled_outer_iterations += 1
                            solver_steps_total += n_ck
                            used_chord_k = False
                            du_k: list[float] = []
                            grad_dot_du = 0.0
                            if (
                                batched_k_plan is not None
                                and HAS_NUMPY
                                and n_ck >= 8
                                and not force_hess_k
                                and chord_streak_k < 3
                                and _cached_h_inv_k is not None
                            ):
                                phi_k, g_np_k, _, f_vk = eval_batched_coop_newton_step(
                                    batched_k_plan,
                                    u_ck,
                                    compute_grad=True,
                                    compute_hess=False,
                                    cap_f_to_ftot=False,
                                )
                                for comp in batched_k_plan["other_comps"]:
                                    mg_c = float(comp["m_conc"])
                                    ents_c = comp["entries"]
                                    zf_c = [
                                        active_group_records[rid]["s_ka"][spos]
                                        * (f_vk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"]))
                                        for _us, _ue, rid, spos in ents_c
                                    ]
                                    for sp_o in comp["subpops"]:
                                        wk = float(sp_o["weight"])
                                        if wk <= 0.0:
                                            continue
                                        idxs_o = sp_o["indices"]
                                        lnz_o, th_o = _eval_subpop_lnz_thetas_only_unified(
                                            comp, sp_o, [zf_c[ri] for ri in idxs_o]
                                        )
                                        mw = mg_c * wk
                                        phi_k += mw * lnz_o
                                        for al, ra in enumerate(idxs_o):
                                            ca = rid_to_ck.get(ents_c[ra][2])
                                            if ca is not None:
                                                g_np_k[ca] += mw * th_o[al]
                                gnorm_k = float(np.max(np.abs(g_np_k))) if n_ck > 0 else 0.0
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
                                if batched_k_plan is not None and HAS_NUMPY:
                                    phi_k, g_np_k, h_flat_k, f_vk = eval_batched_coop_newton_step(
                                        batched_k_plan,
                                        u_ck,
                                        compute_grad=True,
                                        compute_hess=True,
                                        cap_f_to_ftot=False,
                                    )
                                    h_np_k = h_flat_k.reshape((n_ck, n_ck))
                                    for comp in batched_k_plan["other_comps"]:
                                        mg_c = float(comp["m_conc"])
                                        ents_c = comp["entries"]
                                        zf_c = [
                                            active_group_records[rid]["s_ka"][spos]
                                            * (f_vk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"]))
                                            for _us, _ue, rid, spos in ents_c
                                        ]
                                        for sp_o in comp["subpops"]:
                                            wk = float(sp_o["weight"])
                                            if wk <= 0.0:
                                                continue
                                            idxs_o = sp_o["indices"]
                                            lnz_o, th_o, cov_o = _eval_subpop_lnz_thetas_cov_unified(
                                                comp, sp_o, [zf_c[ri] for ri in idxs_o]
                                            )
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
                                    h_mk: Any = h_np_k
                                else:
                                    f_vk = [math.exp(max(-700.0, min(50.0, uc))) for uc in u_ck]
                                    g_vk = [0.0] * n_ck
                                    h_mk = [[0.0] * n_ck for _ in range(n_ck)]
                                    phi_k = 0.0
                                    for ic, rec in enumerate(coupled_recs_k):
                                        fc = f_vk[ic]
                                        ftc = f_tots_k[ic]
                                        if HAS_NUMPY and len(rec["unc_ka_list"]) > 0:
                                            kf_np_k = rec["unc_ka_np"] * fc
                                            dn_np_k = 1.0 + kf_np_k
                                            th_np_k = kf_np_k / dn_np_k
                                            mol_np_k = rec["unc_mol_np"]
                                            bnd_u = float(np.sum(mol_np_k * th_np_k))
                                            diag_u = fc + float(np.sum(mol_np_k * (th_np_k / dn_np_k)))
                                            phi_u = (fc - ftc * u_ck[ic]) + float(
                                                np.sum(
                                                    mol_np_k
                                                    * np.where(
                                                        kf_np_k < 1e8,
                                                        np.log1p(kf_np_k),
                                                        np.log(np.maximum(1.0, kf_np_k)) + 1.0 / np.maximum(1.0, kf_np_k),
                                                    )
                                                )
                                            )
                                        else:
                                            bnd_u = 0.0
                                            diag_u = fc
                                            phi_u = fc - ftc * u_ck[ic]
                                            uks = rec["unc_ka_list"]
                                            ums = rec["unc_mol_list"]
                                            for ui in range(len(uks)):
                                                kf = uks[ui] * fc
                                                dn = 1.0 + kf
                                                th_u = kf / dn
                                                ms = ums[ui]
                                                bnd_u += ms * th_u
                                                diag_u += ms * (th_u / dn)
                                                phi_u += ms * (math.log1p(kf) if kf < 1e8 else (math.log(kf) + 1.0 / kf))
                                        phi_k += phi_u
                                        g_vk[ic] = fc + bnd_u - ftc
                                        h_mk[ic][ic] = diag_u
                                    for comp in coupled_components:
                                        mg_c = float(comp["m_conc"])
                                        ents_c = comp["entries"]
                                        zf_c = [
                                            active_group_records[rid]["s_ka"][spos]
                                            * (f_vk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"]))
                                            for _us, _ue, rid, spos in ents_c
                                        ]
                                        for sp_o in comp["subpops"]:
                                            wk = float(sp_o["weight"])
                                            if wk <= 0.0:
                                                continue
                                            idxs_o = sp_o["indices"]
                                            lnz_o, th_o, cov_o = _eval_subpop_lnz_thetas_cov_unified(
                                                comp, sp_o, [zf_c[ri] for ri in idxs_o]
                                            )
                                            mw = mg_c * wk
                                            phi_k += mw * lnz_o
                                            for al, ra in enumerate(idxs_o):
                                                ca = rid_to_ck.get(ents_c[ra][2])
                                                if ca is None:
                                                    continue
                                                g_vk[ca] += mw * th_o[al]
                                                for bl, rb in enumerate(idxs_o):
                                                    cb = rid_to_ck.get(ents_c[rb][2])
                                                    if cb is not None:
                                                        h_mk[ca][cb] += mw * cov_o[al][bl]
                                gnorm_k = max((abs(v) for v in g_vk), default=0.0)
                                if gnorm_k <= inner_tol:
                                    break
                                if HAS_NUMPY and n_ck >= 8:
                                    try:
                                        h_np_solve = np.array(h_mk, dtype=np.float64, copy=True)
                                        h_np_solve.flat[:: n_ck + 1] += 1e-18
                                        _cached_h_inv_k = np.linalg.inv(h_np_solve)
                                        _cached_h_nck = n_ck
                                        force_hess_k = False
                                        chord_streak_k = 0
                                        du_k = (_cached_h_inv_k @ (-np.asarray(g_vk, dtype=np.float64))).tolist()
                                    except Exception:
                                        _cached_h_inv_k = None
                                        du_k = _solve_spd_linear_system_cholesky(
                                            h_mk.tolist() if hasattr(h_mk, "tolist") else h_mk, [-v for v in g_vk]
                                        )
                                else:
                                    du_k = _solve_spd_linear_system_cholesky(
                                        h_mk.tolist() if hasattr(h_mk, "tolist") else h_mk, [-v for v in g_vk]
                                    )
                                grad_dot_du = math.fsum(g_vk[i] * du_k[i] for i in range(n_ck))
                            prev_gnorm_k = gnorm_k
                            max_duk = max((abs(v) for v in du_k), default=0.0)
                            alp_k = min(1.0, 10.0 / max_duk) if max_duk > 10.0 else 1.0
                            accepted_uk = False
                            for _lsk in range(14):
                                ut_k = [min(u_maxs_k[i], max(-700.0, u_ck[i] + alp_k * du_k[i])) for i in range(n_ck)]
                                if batched_k_plan is not None and HAS_NUMPY:
                                    phi_trial, _, _, f_tk = eval_batched_coop_newton_step(
                                        batched_k_plan,
                                        ut_k,
                                        compute_grad=False,
                                        compute_hess=False,
                                        cap_f_to_ftot=True,
                                    )
                                    for comp in batched_k_plan["other_comps"]:
                                        mg_c = float(comp["m_conc"])
                                        ents_c = comp["entries"]
                                        zf_t = [
                                            active_group_records[rid]["s_ka"][spos]
                                            * (f_tk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"]))
                                            for _us, _ue, rid, spos in ents_c
                                        ]
                                        for sp_o in comp["subpops"]:
                                            wk = float(sp_o["weight"])
                                            if wk <= 0.0:
                                                continue
                                            idxs_o = sp_o["indices"]
                                            lnz_t, _ = _eval_subpop_lnz_thetas_only_unified(
                                                comp, sp_o, [zf_t[ri] for ri in idxs_o]
                                            )
                                            phi_trial += (mg_c * wk) * lnz_t
                                else:
                                    f_tk = [min(f_tots_k[i], math.exp(ut_k[i])) for i in range(n_ck)]
                                    phi_trial = 0.0
                                    for ic, rec in enumerate(coupled_recs_k):
                                        fc_t = f_tk[ic]
                                        ftc_t = f_tots_k[ic]
                                        if HAS_NUMPY and len(rec["unc_ka_list"]) > 0:
                                            kf_t = rec["unc_ka_np"] * fc_t
                                            phi_trial += (fc_t - ftc_t * ut_k[ic]) + float(
                                                np.sum(
                                                    rec["unc_mol_np"]
                                                    * np.where(
                                                        kf_t < 1e8,
                                                        np.log1p(kf_t),
                                                        np.log(np.maximum(1.0, kf_t)) + 1.0 / np.maximum(1.0, kf_t),
                                                    )
                                                )
                                            )
                                        else:
                                            phi_trial += fc_t - ftc_t * ut_k[ic]
                                            uks_t = rec["unc_ka_list"]
                                            ums_t = rec["unc_mol_list"]
                                            for ui in range(len(uks_t)):
                                                kft = uks_t[ui] * fc_t
                                                phi_trial += ums_t[ui] * (math.log1p(kft) if kft < 1e8 else (math.log(kft) + 1.0 / kft))
                                    for comp in coupled_components:
                                        mg_c = float(comp["m_conc"])
                                        ents_c = comp["entries"]
                                        zf_t = [
                                            active_group_records[rid]["s_ka"][spos]
                                            * (f_tk[rid_to_ck[rid]] if rid in rid_to_ck else float(active_group_records[rid]["f_free"]))
                                            for _us, _ue, rid, spos in ents_c
                                        ]
                                        for sp_o in comp["subpops"]:
                                            wk = float(sp_o["weight"])
                                            if wk <= 0.0:
                                                continue
                                            idxs_o = sp_o["indices"]
                                            lnz_t, _ = _eval_subpop_lnz_thetas_only_unified(
                                                comp, sp_o, [zf_t[ri] for ri in idxs_o]
                                            )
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

                if var_subpops:
                    _apply_var_masses_and_re_solve(
                        m_var_cur,
                        inner_tol=(1e-5 if _defer_coupled_solve_to_kinetic_loop else 1e-14),
                        refresh_thetas=False,
                    )
                    m_var_eq = _eval_eq_var_masses_at_current_f()
                    res_var = [m_var_eq[i] - m_var_cur[i] for i in range(len(var_subpops))]
                    cur_mrna_res = max((abs(v) for v in res_var), default=0.0)
                    aa_hist: list[tuple[list[float], list[float]]] = []
                    n_var = len(var_subpops)
                    c_caps = [var_subpops[i][2] for i in range(n_var)]
                    thetas_refreshed_cur = False

                    for km_iter in range(200):
                        _ec.check_cooperative_cancel()
                        if cur_mrna_res <= 1e-13:
                            if not thetas_refreshed_cur:
                                _refresh_all_component_thetas()
                                thetas_refreshed_cur = True
                            if _compute_max_coupled_mass_residual(active_group_records) > 1e-13:
                                _apply_var_masses_and_re_solve(m_var_cur, inner_tol=1e-14, refresh_thetas=True)
                                thetas_refreshed_cur = True
                                m_var_eq = _eval_eq_var_masses_at_current_f()
                                res_var = [m_var_eq[i] - m_var_cur[i] for i in range(n_var)]
                                cur_mrna_res = max((abs(v) for v in res_var), default=0.0)
                            if cur_mrna_res <= 1e-13 and _compute_max_coupled_mass_residual(active_group_records) <= 1e-13:
                                break
                        coupled_kinetic_mrna_iters += 1
                        step_in_tol = 1e-14 if cur_mrna_res <= 1e-8 else min(1e-7, max(1e-13, 1e-3 * cur_mrna_res))
                        aa_hist.append((list(m_var_cur), list(res_var)))
                        if len(aa_hist) > 6:
                            aa_hist.pop(0)

                        used_aa = False
                        if len(aa_hist) >= 2:
                            k_aa = len(aa_hist) - 1
                            dm_cols: list[list[float]] = []
                            dr_cols: list[list[float]] = []
                            frob_dr = 0.0
                            for j_a in range(k_aa):
                                m0_a, r0_a = aa_hist[j_a]
                                m1_a, r1_a = aa_hist[j_a + 1]
                                dm_j = [m1_a[i] - m0_a[i] for i in range(n_var)]
                                dr_j = [r1_a[i] - r0_a[i] for i in range(n_var)]
                                frob_dr += math.fsum(v * v for v in dr_j)
                                dm_cols.append(dm_j)
                                dr_cols.append(dr_j)
                            if frob_dr > 1e-300:
                                reg_aa = max(1e-30, 1e-22 * frob_dr)
                                gram_aa = [[0.0] * k_aa for _ in range(k_aa)]
                                rhs_aa = [0.0] * k_aa
                                for a_i in range(k_aa):
                                    dra = dr_cols[a_i]
                                    rhs_aa[a_i] = math.fsum(dra[i] * res_var[i] for i in range(n_var))
                                    for b_i in range(a_i, k_aa):
                                        drb = dr_cols[b_i]
                                        ip_ab = math.fsum(dra[i] * drb[i] for i in range(n_var))
                                        if a_i == b_i:
                                            ip_ab += reg_aa
                                        gram_aa[a_i][b_i] = ip_ab
                                        gram_aa[b_i][a_i] = ip_ab
                                gamma_aa = _solve_spd_linear_system_cholesky(gram_aa, rhs_aa)
                                if all(math.isfinite(gv) and abs(gv) <= 1e6 for gv in gamma_aa):
                                    m_aa = list(m_var_eq)
                                    for j_a in range(k_aa):
                                        gj = gamma_aa[j_a]
                                        dmj = dm_cols[j_a]
                                        drj = dr_cols[j_a]
                                        for i in range(n_var):
                                            m_aa[i] -= gj * (dmj[i] + drj[i])
                                    for i in range(n_var):
                                        if m_aa[i] < 0.0:
                                            m_aa[i] = 0.0
                                        elif m_aa[i] > c_caps[i]:
                                            m_aa[i] = c_caps[i]
                                    _apply_var_masses_and_re_solve(m_aa, inner_tol=step_in_tol)
                                    eq_aa = _eval_eq_var_masses_at_current_f()
                                    res_aa = [eq_aa[i] - m_aa[i] for i in range(n_var)]
                                    norm_aa = max((abs(v) for v in res_aa), default=0.0)
                                    if norm_aa < cur_mrna_res or norm_aa <= 1e-13:
                                        m_var_cur = m_aa
                                        m_var_eq = eq_aa
                                        res_var = res_aa
                                        cur_mrna_res = norm_aa
                                        thetas_refreshed_cur = False
                                        used_aa = True

                        if not used_aa:
                            damp_p = 1.0 if km_iter < 4 else 0.70
                            m_pic = [
                                max(0.0, min(c_caps[i], m_var_cur[i] + damp_p * res_var[i]))
                                for i in range(n_var)
                            ]
                            _apply_var_masses_and_re_solve(m_pic, inner_tol=step_in_tol)
                            thetas_refreshed_cur = False
                            m_var_cur = m_pic
                            m_var_eq = _eval_eq_var_masses_at_current_f()
                            res_var = [m_var_eq[i] - m_var_cur[i] for i in range(n_var)]
                            cur_mrna_res = max((abs(v) for v in res_var), default=0.0)

                    if not thetas_refreshed_cur:
                        _refresh_all_component_thetas()
                    # Independent post-loop verification of BOTH subpopulation & gene-level mRNA steady-state residuals!
                    m_var_eq_fin = _eval_eq_var_masses_at_current_f()
                    _m_var_eq_fin_saved = m_var_eq_fin
                    sub_res_fin = max(
                        (abs(m_var_cur[i] - m_var_eq_fin[i]) for i in range(n_var)),
                        default=0.0,
                    )
                    gene_res_fin = 0.0
                    for gi_chk, v_idxs_chk in var_indices_by_gi.items():
                        m_eq_gene = const_mass_by_gi[gi_chk] + math.fsum(m_var_eq_fin[vi] for vi in v_idxs_chk)
                        dg_fin = abs(m_conc_ss_by_gi[gi_chk] - m_eq_gene)
                        if dg_fin > gene_res_fin:
                            gene_res_fin = dg_fin
                    if HAS_NUMPY:
                        for _rec_fin in active_group_records:
                            if "_s_gi_np" in _rec_fin and isinstance(_rec_fin.get("mol_site"), np.ndarray):
                                _rec_fin["s_mol"] = _rec_fin["mol_site"].tolist()
                            if isinstance(_rec_fin.get("unc_mol_np"), np.ndarray):
                                _rec_fin["unc_mol_list"] = _rec_fin["unc_mol_np"].tolist()
                    mrna_steady_state_max_residual = max(sub_res_fin, gene_res_fin)
                    mrna_steady_state_converged = bool(
                        math.isfinite(mrna_steady_state_max_residual) and mrna_steady_state_max_residual <= 1e-12
                    )
                    if include_coupled_snapshot and not only_coupled_snapshot and fixed_loaded_risc_by_mirna is None:
                        _covered_pos_guides_dose: set[str] = {
                            str(m_k) for m_k, w_k in mirna_weights.items() if float(w_k) > 0.0
                        }
                        _tdmd_pot_dose: dict[str, float] = {}
                        for _tg_d, _tspecs_d in _ec.HUMAN_ENDOGENOUS_TDMD_TRIGGERS.items():
                            _gi_td_d = g2i.get(_tg_d)
                            if _gi_td_d is not None and m_conc_list[_gi_td_d] > 0.0:
                                _m_tr_d = m_conc_list[_gi_td_d]
                                for _ts_d in _tspecs_d:
                                    _mt_d = str(_ts_d["mirna"])
                                    _tdmd_pot_dose[_mt_d] = _tdmd_pot_dose.get(_mt_d, 0.0) + _m_tr_d * (float(_ts_d.get("k_cat", 10.0)) / 10.0)
                        for _m_ex_d, _dv_ex_d in tdmd_demand_by_guide.items():
                            if _dv_ex_d > _tdmd_pot_dose.get(_m_ex_d, 0.0):
                                _tdmd_pot_dose[_m_ex_d] = _dv_ex_d
                        _warm_m_var_dose: list[float] = list(m_var_cur)

                        def _dose_re_solve_closure(d_weights_in: dict[str, float]) -> tuple[list[float], list[float]] | None:
                            nonlocal _cached_batched_k_plan, _cached_h_inv_k
                            for _mk_d, _wv_d in d_weights_in.items():
                                if float(_wv_d) > 0.0 and str(_mk_d) not in _covered_pos_guides_dose:
                                    return None
                            _cur_w_d = math.fsum(max(0.0, float(v)) for v in d_weights_in.values())
                            if _cur_w_d <= 0.0:
                                return None
                            _eff_tdmd_d: dict[str, float] = {}
                            _has_tdmd_d = False
                            for _mk_d, _rw_d in d_weights_in.items():
                                _wv = max(0.0, float(_rw_d))
                                if _wv > 0.0 and _mk_d in _tdmd_pot_dose and _tdmd_pot_dose[_mk_d] > 0.0:
                                    _d_tr = _tdmd_pot_dose[_mk_d]
                                    _w_sh = _wv / max(1e-12, _cur_w_d)
                                    _sat_f = 1.0 / (1.0 + 8.0 * _w_sh)
                                    _eff_tdmd_d[_mk_d] = _wv * (1.0 / (1.0 + 25.0 * _d_tr * _sat_f))
                                    _has_tdmd_d = True
                                else:
                                    _eff_tdmd_d[_mk_d] = _wv
                            _den_c0_d = tau_turn * max(1e-6, 1.0 - f_eff)
                            _num_sc_d = f_eff + _den_c0_d
                            _w_sum_eff_d = math.fsum(_eff_tdmd_d.values()) if (_has_tdmd_d and use_loading_comp) else _cur_w_d
                            _den_sc_d = max(1e-18, _den_c0_d * ref_w_sum + f_eff * _w_sum_eff_d)
                            _f_acc_d: dict[str, float] = {}
                            for _mn_d, _wv_e in _eff_tdmd_d.items():
                                if _wv_e <= 0.0:
                                    continue
                                if use_loading_comp:
                                    _fl_d = (rho * f_eff) * (_num_sc_d * _wv_e) / _den_sc_d
                                else:
                                    _fl_d = (rho * f_eff) * (_wv_e / max(1e-12, ref_w_sum))
                                if target_accessible_fractions is not None and _mn_d in target_accessible_fractions:
                                    _fl_d *= max(0.0, min(1.0, float(target_accessible_fractions[_mn_d])))
                                _f_acc_d[_mn_d] = _fl_d
                            _ka_changed_d = False
                            for _rec_d in active_group_records:
                                _old_ft = float(_rec_d["f_tot"])
                                _ents_d = [(_mn, _f_acc_d[_mn]) for _mn in _rec_d["all_member_names"] if _f_acc_d.get(_mn, 0.0) > 0.0]
                                _new_ft = math.fsum(_fm for _, _fm in _ents_d)
                                _rec_d["members"] = _ents_d
                                _rec_d["f_tot"] = _new_ft
                                _rec_d["m_shares"] = [(_mn, _fm / _new_ft) for _mn, _fm in _ents_d] if _new_ft > 0.0 else []
                                if _new_ft <= 0.0:
                                    _rec_d["f_free"] = 0.0
                                    if _old_ft > 0.0 and _rec_d["coupled_refs"]:
                                        _ka_changed_d = True
                                else:
                                    if _old_ft <= 0.0 and _rec_d["coupled_refs"]:
                                        _ka_changed_d = True
                                    if _old_ft > 0.0 and 0.0 < float(_rec_d["f_free"]) <= _old_ft:
                                        _rec_d["f_free"] = min(_new_ft * 0.999999, max(1e-30, float(_rec_d["f_free"]) * (_new_ft / _old_ft)))
                                    else:
                                        _rec_d["f_free"] = 0.5 * _new_ft
                                    _new_rep_m = str(_ents_d[0][0])
                                    if _new_rep_m != _rec_d.get("cur_rep_m_name", "") and not _rec_d.get("is_masked_guide"):
                                        _rec_d["cur_rep_m_name"] = _new_rep_m
                                        _rseq_d = all_mirna_seqs.get(_new_rep_m, "")
                                        _um_s = float(_rec_d["utr_site_mass_sum"])
                                        _uk_s = float(_rec_d["utr_ka_weighted_sum"])
                                        _eff_cds_f = max(0.0, float(cds_decoy_demand_fraction))
                                        _eff_sp_f = max(0.0, float(nonconserved_seed_sponge_fraction))
                                        _cds_bm_d, _cds_ka_d = 0.0, 0.0
                                        if _eff_cds_f > 0.0 and int(_rec_d.get("cds_pool_spos", -1)) >= 0:
                                            _cds_bm_d, _cds_ka_d = _ec.compute_cds_decoy_demand_params(
                                                _rseq_d, _um_s, _tot_expr_mass_const, (_uk_s / _um_s if _um_s > 0.0 else 1.0), _eff_cds_f,
                                                modeled_expressed_genes=_n_modeled_pos_const, nonconserved_sponge_fraction=_eff_sp_f,
                                                cds_sponge_overlap_mode=cds_sponge_overlap_mode,
                                            )
                                            _cp_i = int(_rec_d["cds_pool_spos"])
                                            _rec_d["cds_base_mol"] = _cds_bm_d
                                            _rec_d["cds_ka"] = _cds_ka_d
                                            _rec_d["s_ka"][_cp_i] = _cds_ka_d
                                            if HAS_NUMPY:
                                                _rec_d["ka_arr"][_cp_i] = _cds_ka_d
                                        if _eff_sp_f > 0.0 and int(_rec_d.get("sponge_pool_spos", -1)) >= 0:
                                            _sp_bm_d, _sp_ka_d = _ec.compute_nonconserved_seed_sponge_params(
                                                _rseq_d, _um_s, _tot_expr_mass_const, (_uk_s / _um_s if _um_s > 0.0 else 1.25), _eff_sp_f,
                                                modeled_expressed_genes=_n_modeled_pos_const, expressed_mean_3utr_length_nt=expressed_mean_3utr_len_sp,
                                                shield_short_housekeeping_utrs=(str(local_accessibility_mode or "off").strip().lower() not in {"", "off", "none"}),
                                                cds_decoy_effective_demand=(_cds_bm_d * _cds_ka_d), cds_sponge_overlap_mode=cds_sponge_overlap_mode,
                                            )
                                            _sp_i = int(_rec_d["sponge_pool_spos"])
                                            _rec_d["sponge_base_mol"] = _sp_bm_d
                                            _rec_d["sponge_ka"] = _sp_ka_d
                                            _rec_d["s_ka"][_sp_i] = _sp_ka_d
                                            if HAS_NUMPY:
                                                _rec_d["ka_arr"][_sp_i] = _sp_ka_d
                                        if _rec_d["coupled_refs"]:
                                            _cr_d = _rec_d["coupled_refs"]
                                            _uka_d = [_rec_d["s_ka"][_ix] for _ix in range(len(_rec_d["s_ka"])) if _ix not in _cr_d]
                                            _rec_d["unc_ka_list"] = _uka_d
                                            if HAS_NUMPY:
                                                _rec_d["unc_ka_np"] = np.asarray(_uka_d, dtype=np.float64)
                                            _ka_changed_d = True
                            if _ka_changed_d:
                                _cached_batched_k_plan = None
                                _cached_h_inv_k = None
                            _mv_d = list(_warm_m_var_dose)
                            _apply_var_masses_and_re_solve(_mv_d, inner_tol=1e-6, refresh_thetas=False)
                            _meq_d = _eval_eq_var_masses_at_current_f()
                            _res_d = [_meq_d[i] - _mv_d[i] for i in range(n_var)]
                            _cur_r_d = max((abs(v) for v in _res_d), default=0.0)
                            _aa_d: list[tuple[list[float], list[float]]] = []
                            _th_ref_d = False
                            for _km_d in range(200):
                                _ec.check_cooperative_cancel()
                                if _cur_r_d <= 1e-13:
                                    if not _th_ref_d:
                                        _refresh_all_component_thetas()
                                        _th_ref_d = True
                                    if _compute_max_coupled_mass_residual(active_group_records) > 1e-13:
                                        _apply_var_masses_and_re_solve(_mv_d, inner_tol=1e-14, refresh_thetas=True)
                                        _th_ref_d = True
                                        _meq_d = _eval_eq_var_masses_at_current_f()
                                        _res_d = [_meq_d[i] - _mv_d[i] for i in range(n_var)]
                                        _cur_r_d = max((abs(v) for v in _res_d), default=0.0)
                                    if _cur_r_d <= 1e-13 and _compute_max_coupled_mass_residual(active_group_records) <= 1e-13:
                                        break
                                _tol_d = 1e-14 if _cur_r_d <= 1e-8 else min(1e-7, max(1e-13, 1e-3 * _cur_r_d))
                                _aa_d.append((list(_mv_d), list(_res_d)))
                                if len(_aa_d) > 6:
                                    _aa_d.pop(0)
                                _used_aa_d = False
                                if len(_aa_d) >= 2:
                                    _ka = len(_aa_d) - 1
                                    _dm_c: list[list[float]] = []
                                    _dr_c: list[list[float]] = []
                                    _fdr = 0.0
                                    for _ja in range(_ka):
                                        _m0a, _r0a = _aa_d[_ja]
                                        _m1a, _r1a = _aa_d[_ja + 1]
                                        _dmj = [_m1a[i] - _m0a[i] for i in range(n_var)]
                                        _drj = [_r1a[i] - _r0a[i] for i in range(n_var)]
                                        _fdr += math.fsum(v * v for v in _drj)
                                        _dm_c.append(_dmj)
                                        _dr_c.append(_drj)
                                    if _fdr > 1e-300:
                                        _reg_a = max(1e-30, 1e-22 * _fdr)
                                        _grm = [[0.0] * _ka for _ in range(_ka)]
                                        _rhs = [0.0] * _ka
                                        for _ai in range(_ka):
                                            _dra = _dr_c[_ai]
                                            _rhs[_ai] = math.fsum(_dra[i] * _res_d[i] for i in range(n_var))
                                            for _bi in range(_ai, _ka):
                                                _ip = math.fsum(_dra[i] * _dr_c[_bi][i] for i in range(n_var))
                                                if _ai == _bi:
                                                    _ip += _reg_a
                                                _grm[_ai][_bi] = _ip
                                                _grm[_bi][_ai] = _ip
                                        _gam = _solve_spd_linear_system_cholesky(_grm, _rhs)
                                        if all(math.isfinite(gv) and abs(gv) <= 1e6 for gv in _gam):
                                            _maa = list(_meq_d)
                                            for _ja in range(_ka):
                                                _gj = _gam[_ja]
                                                _dmj = _dm_c[_ja]
                                                _drj = _dr_c[_ja]
                                                for i in range(n_var):
                                                    _maa[i] -= _gj * (_dmj[i] + _drj[i])
                                            for i in range(n_var):
                                                if _maa[i] < 0.0:
                                                    _maa[i] = 0.0
                                                elif _maa[i] > c_caps[i]:
                                                    _maa[i] = c_caps[i]
                                            _apply_var_masses_and_re_solve(_maa, inner_tol=_tol_d)
                                            _eqa = _eval_eq_var_masses_at_current_f()
                                            _rsa = [_eqa[i] - _maa[i] for i in range(n_var)]
                                            _nma = max((abs(v) for v in _rsa), default=0.0)
                                            if _nma < _cur_r_d or _nma <= 1e-13:
                                                _mv_d = _maa
                                                _meq_d = _eqa
                                                _res_d = _rsa
                                                _cur_r_d = _nma
                                                _th_ref_d = False
                                                _used_aa_d = True
                                if not _used_aa_d:
                                    _dmp = 1.0 if _km_d < 4 else 0.70
                                    _mpic = [max(0.0, min(c_caps[i], _mv_d[i] + _dmp * _res_d[i])) for i in range(n_var)]
                                    _apply_var_masses_and_re_solve(_mpic, inner_tol=_tol_d)
                                    _th_ref_d = False
                                    _mv_d = _mpic
                                    _meq_d = _eval_eq_var_masses_at_current_f()
                                    _res_d = [_meq_d[i] - _mv_d[i] for i in range(n_var)]
                                    _cur_r_d = max((abs(v) for v in _res_d), default=0.0)
                            if not _th_ref_d:
                                _refresh_all_component_thetas()
                            _meq_fin_d = _eval_eq_var_masses_at_current_f()
                            _warm_m_var_dose[:] = _mv_d
                            _surv_d = [1.0] * len(genes)
                            for _gik, (_hexp_d, _z0_d, _specs_d) in kin_specs_by_gi.items():
                                _gs_d = site_locs_by_gi.get(_gik, [])
                                _srat_d = 0.0
                                _mtot_d = 0.0
                                for _isp_d, (_wb_d, _sref_d, _cunr_d, _jlb_d) in enumerate(_specs_d):
                                    if _wb_d <= 0.0:
                                        continue
                                    if not _jlb_d:
                                        _sbr_d = 1.0
                                        _msub_d = _cunr_d
                                    elif (_gik, _isp_d) in _spec_vidx_map and _cunr_d > 0.0:
                                        _msub_d = _meq_fin_d[_spec_vidx_map[(_gik, _isp_d)]]
                                        _sbr_d = _msub_d / _cunr_d
                                    else:
                                        _sbr_d, _ = _eval_kin_subpop_surv(_hexp_d, _gs_d, _jlb_d, collect_alloc=False)
                                        _msub_d = _cunr_d * _sbr_d
                                    _srat_d += _wb_d * (_sbr_d / _sref_d)
                                    _mtot_d += _msub_d
                                m_conc_ss_by_gi[_gik] = _mtot_d
                                _surv_d[_gik] = max(1e-12, min(1.0, _srat_d / _z0_d))
                            if HAS_NUMPY:
                                _mss_arr_d = np.asarray(m_conc_ss_by_gi, dtype=np.float64)
                                _bnd_arr_d = np.zeros(len(genes), dtype=np.float64)
                                for _rec_d in active_group_records:
                                    _ff_d = float(_rec_d["f_free"])
                                    if _ff_d <= 0.0 and not _rec_d["coupled_refs"]:
                                        continue
                                    _occ_d = (_rec_d["ka_arr"] * _ff_d) / (1.0 + _rec_d["ka_arr"] * _ff_d)
                                    for _sp_d, (_cid_d, _rp_d) in _rec_d["coupled_refs"].items():
                                        _occ_d[_sp_d] = coupled_components[_cid_d]["thetas"][_rp_d]
                                    _sgi_d = _rec_d["_s_gi_np"]
                                    _pos_m = (_sgi_d >= 0) & (_occ_d > 0.0)
                                    if np.any(_pos_m):
                                        _gi_p = _sgi_d[_pos_m]
                                        _mol_p = _rec_d["mol_site"][_pos_m]
                                        _mss_p = _mss_arr_d[_gi_p]
                                        _air_p = np.where(
                                            _mss_p > 1e-30,
                                            np.clip(_mol_p / np.maximum(1e-300, _mss_p), 0.0, 1.0),
                                            np.asarray(_rec_d["s_air"], dtype=np.float64)[_pos_m],
                                        )
                                        _bnd_arr_d += np.bincount(_gi_p, weights=_occ_d[_pos_m] * _air_p, minlength=len(genes))
                                _bnd_d = _bnd_arr_d.tolist()
                            else:
                                _bnd_d = [0.0] * len(genes)
                                for _rec_d in active_group_records:
                                    _ff_d = float(_rec_d["f_free"])
                                    _cr_d2 = _rec_d["coupled_refs"]
                                    for _ix_d, _gi_d in enumerate(_rec_d["s_gi"]):
                                        if _gi_d < 0:
                                            continue
                                        _th_d = (
                                            coupled_components[_cr_d2[_ix_d][0]]["thetas"][_cr_d2[_ix_d][1]]
                                            if _ix_d in _cr_d2
                                            else (_rec_d["s_ka"][_ix_d] * _ff_d) / (1.0 + _rec_d["s_ka"][_ix_d] * _ff_d)
                                        )
                                        if _th_d <= 0.0:
                                            continue
                                        _eair_d = (
                                            min(1.0, max(0.0, float(_rec_d["mol_site"][_ix_d]) / m_conc_ss_by_gi[_gi_d]))
                                            if m_conc_ss_by_gi[_gi_d] > 1e-30
                                            else _rec_d["s_air"][_ix_d]
                                        )
                                        _bnd_d[_gi_d] += _th_d * _eair_d
                            return _surv_d, _bnd_d

                        _dose_re_solver_fn = _dose_re_solve_closure
                else:
                    mrna_steady_state_max_residual = 0.0
                    mrna_steady_state_converged = True

            # Evaluate final per-isoform calibrated effective survivals & surviving isoform share shifts
            _fast_skip_alloc_fin = bool(point_prediction_only and skip_isoform_bounds_and_alloc and _m_var_eq_fin_saved is not None)
            for gi_k, (has_exp_k, z0_eff, specs_b) in kin_specs_by_gi.items():
                gn_k = genes[gi_k]
                g_sites_k = site_locs_by_gi.get(gi_k, [])
                s_ratio_sum = 0.0
                m_sub_fin: list[float] = []
                rep_b_acc: dict[str, float] = {}
                for idx_sp_b, (w_b, s_ref_b, c_unrep_b, jl_b) in enumerate(specs_b):
                    if w_b <= 0.0:
                        m_sub_fin.append(0.0)
                        continue
                    if not jl_b:
                        sb_r, al_b = 1.0, {}
                        m_sub_v = c_unrep_b
                    elif _fast_skip_alloc_fin and _m_var_eq_fin_saved is not None and (gi_k, idx_sp_b) in _spec_vidx_map and c_unrep_b > 0.0:
                        m_sub_v = _m_var_eq_fin_saved[_spec_vidx_map[(gi_k, idx_sp_b)]]
                        sb_r = m_sub_v / c_unrep_b
                        al_b = {}
                    else:
                        sb_r, al_b = _eval_kin_subpop_surv(has_exp_k, g_sites_k, jl_b, collect_alloc=True)
                        m_sub_v = c_unrep_b * sb_r
                    s_ratio_sum += w_b * (sb_r / s_ref_b)
                    m_sub_fin.append(m_sub_v)
                    if al_b:
                        loss_ub = (w_b / s_ref_b) * (1.0 - sb_r)
                        for mn_b, fr_b in al_b.items():
                            rep_b_acc[mn_b] = rep_b_acc.get(mn_b, 0.0) + loss_ub * fr_b
                tot_m_sub = math.fsum(m_sub_fin)
                m_conc_ss_by_gi[gi_k] = tot_m_sub
                if len(m_sub_fin) >= 2 and tot_m_sub > 0.0:
                    surviving_isoform_shares_by_gene[gn_k] = [round(mv / tot_m_sub, 8) for mv in m_sub_fin]
                kinetic_surv_override_by_gi[gi_k] = max(1e-12, min(1.0, s_ratio_sum / z0_eff))
                if rep_b_acc:
                    kinetic_rep_alloc_by_gi[gi_k] = {mn_b: v_b / z0_eff for mn_b, v_b in rep_b_acc.items()}

    if only_coupled_snapshot:
        for rec in active_group_records:
            f_tot_s = float(rec["f_tot"])
            f_free_s = float(rec["f_free"])
            c_refs_s: dict[int, tuple[int, int]] = rec["coupled_refs"]
            if HAS_NUMPY:
                occ_s = (rec["ka_arr"] * f_free_s) / (1.0 + rec["ka_arr"] * f_free_s)
                for spos_s, (cid_s, rpos_s) in c_refs_s.items():
                    occ_s[spos_s] = coupled_components[cid_s]["thetas"][rpos_s]
                rec["occ_list"] = occ_s.tolist()
            else:  # pragma: no cover
                rec["occ_list"] = [
                    coupled_components[c_refs_s[i_s][0]]["thetas"][c_refs_s[i_s][1]]
                    if i_s in c_refs_s
                    else (rec["s_ka"][i_s] * f_free_s) / (1.0 + rec["s_ka"][i_s] * f_free_s)
                    for i_s in range(len(rec["s_gi"]))
                ]
            rec["m_shares"] = [(m_name, fm / f_tot_s) for m_name, fm in rec["members"]]
        return (
            [],
            set(),
            {
                "_coupled_solver_snapshot": {
                    "genes": genes,
                    "g2i": g2i,
                    "m_conc_list": m_conc_list,
                    "m_conc_ss_by_gi": m_conc_ss_by_gi,
                    "active_group_records": active_group_records,
                    "coupled_components": coupled_components,
                    "eff_overlap_mode": eff_overlap_mode,
                    "eff_steric_gap_nt": eff_steric_gap_nt,
                    "eff_survival_formula": eff_survival_formula,
                    "eff_cal_mode": eff_cal_mode,
                    "is_baseline_state": is_baseline_state,
                    "eff_close_site_mode": eff_close_site_mode,
                    "kinetic_subpop_table": kinetic_subpop_table_snap,
                    "bg_sink_cap": bg_sink_cap,
                    "all_mirna_seqs": all_mirna_seqs,
                    "expressed_mean_3utr_len_sp": expressed_mean_3utr_len_sp,
                    "_tot_expr_mass_const": _tot_expr_mass_const,
                    "_n_modeled_pos_const": _n_modeled_pos_const,
                    "cds_decoy_demand_fraction": float(cds_decoy_demand_fraction),
                    "nonconserved_seed_sponge_fraction": float(nonconserved_seed_sponge_fraction),
                    "cds_sponge_overlap_mode": str(cds_sponge_overlap_mode),
                    "local_accessibility_mode": str(local_accessibility_mode),
                    "apo_ago2_turnover_ratio": float(tau_turn),
                    "f_eff": float(f_eff),
                    "use_loading_comp": bool(use_loading_comp),
                    "use_target_dep": bool(use_target_dep),
                    "max_mrna_molecules": int(max_mrna_molecules),
                    "mrna_profile": mrna_profile,
                }
            },
            {},
        )

    rep_by_gene_mirna: dict[str, dict[str, float]] = {}
    bound_by_gene_mirna: dict[str, dict[str, float]] = {}
    bound_total_by_gi: dict[int, float] = {}
    adopted_site_details_by_gene: dict[str, list[dict[str, Any]]] = {}
    meta_by_gene_mirna: dict[tuple[str, str], tuple[str, int, str, str, float, float]] = {}
    gene_active_sites_by_gi: dict[int, list[tuple[int, int]]] = {}
    total_free_risc_frac = total_free_unmatched_groups
    total_bound_risc_frac = total_bg_sink_bound_frac
    max_conservation_err = 0.0
    all_occupancies_finite = True

    for rec in active_group_records:
        rec_id_cur = int(rec["rec_id"])
        f_tot = float(rec["f_tot"])
        f_free = float(rec["f_free"])
        if not math.isfinite(f_free):
            all_occupancies_finite = False
        m_entries = rec["members"]
        fam_display = str(rec["fam_display"])
        s_gi = rec["s_gi"]
        s_air = rec["s_air"]
        s_eff = rec["s_eff"]
        s_meta = rec["s_meta"]
        c_refs_fin: dict[int, tuple[int, int]] = rec["coupled_refs"]

        if HAS_NUMPY:
            occ_arr = (rec["ka_arr"] * f_free) / (1.0 + rec["ka_arr"] * f_free)
            for spos, (cid, rpos) in c_refs_fin.items():
                occ_arr[spos] = coupled_components[cid]["thetas"][rpos]
            grp_bound = float(np.sum(rec["mol_site"] * occ_arr))
            occ_list = occ_arr.tolist()
        else:  # pragma: no cover
            occ_list = []
            for i in range(len(s_gi)):
                if i in c_refs_fin:
                    cid, rpos = c_refs_fin[i]
                    occ_list.append(coupled_components[cid]["thetas"][rpos])
                else:
                    kf = rec["s_ka"][i] * f_free
                    occ_list.append(kf / (1.0 + kf))
            grp_bound = math.fsum(rec["s_mol"][i] * occ_list[i] for i in range(len(s_gi)))

        rec["occ_list"] = occ_list
        m_shares = [(m_name, fm / f_tot) for m_name, fm in m_entries]
        rec["m_shares"] = m_shares
        if not math.isfinite(grp_bound) or not all(math.isfinite(th) for th in occ_list):
            all_occupancies_finite = False

        total_bound_risc_frac += grp_bound
        if use_target_dep:
            total_free_risc_frac += f_free
            max_conservation_err = max(max_conservation_err, abs((f_free + grp_bound) - f_tot))
        else:
            total_free_risc_frac += f_tot

        for m_name, m_sh in m_shares:
            fl_m, fa_m, fs_m = guide_loaded_map.get(m_name, (f_tot * m_sh, f_tot * m_sh, 0.0))
            f_fr_g = (f_free if use_target_dep else f_tot) * m_sh
            per_guide_conservation[m_name] = {
                "loadedAgo2PerMrna": round(fl_m, 12),
                "sequesteredAgo2PerMrna": round(fs_m, 12),
                "accessibleAgo2PerMrna": round(fa_m, 12),
                "freeAgo2PerMrna": round(f_fr_g, 12),
                "boundAgo2PerMrna": round(grp_bound * m_sh, 12),
                "freeAgo2ConcentrationPm": round(_ec.estimate_free_ago2_concentration_pm(f_fr_g, tissue_code=tissue_code), 4),
            }

        gene_bound_fam: dict[int, float] = {}
        gene_lrep_meta: dict[int, float] = {}
        gene_site_cnt_fam: Counter[str] = Counter()
        gene_meta_first: dict[str, tuple[str, str, str, float]] = {}

        s_has_kd_rec: list[bool] = rec.get("s_has_kd") or [False] * len(s_gi)
        need_meta_first = bool(include_match_rows and not skip_per_mirna_gene_maps)
        for idx_s, theta in enumerate(occ_list):
            if theta <= 0.0:
                continue
            gi = s_gi[idx_s]
            if gi < 0:
                total_bg_sink_bound_frac += rec["s_mol"][idx_s] * theta
                continue
            gene_active_sites_by_gi.setdefault(gi, []).append((rec_id_cur, idx_s))
            if mrna_steady_state_applicable and m_conc_ss_by_gi[gi] > 1e-30:
                eff_air_s = min(1.0, max(0.0, float(rec["s_mol"][idx_s]) / m_conc_ss_by_gi[gi]))
            else:
                eff_air_s = s_air[idx_s]
            db = theta * eff_air_s
            gene_bound_fam[gi] = gene_bound_fam.get(gi, 0.0) + db
            if need_meta_first or collect_adopted_site_details:
                dl_m = db * float(rec["s_raw_eff"][idx_s])
                gene_lrep_meta[gi] = gene_lrep_meta.get(gi, 0.0) + dl_m
                gn, tx, us, ue, stype, u_gs = s_meta[idx_s]
                gene_site_cnt_fam[gn] += 1
                if gn not in gene_meta_first:
                    span_s = f"{us}-{ue}" if ue > 0 else ""
                    gene_meta_first[gn] = (tx, stype, span_s, eff_air_s)
                if collect_adopted_site_details:
                    kd_lbl = "biochemical_ln_kd" if s_has_kd_rec[idx_s] else "context_score_fallback"
                    g_det_list = adopted_site_details_by_gene.setdefault(gn, [])
                    for m_name, m_sh in m_shares:
                        g_det_list.append(
                            {
                                "mirna": m_name,
                                "transcriptId": tx,
                                "utrStart": int(us),
                                "utrEnd": int(ue),
                                "siteType": stype,
                                "baselineIsoformShare": round(float(u_gs), 6),
                                "survivingIsoformShare": round(float(eff_air_s), 6),
                                "conditionalOccupancy": round(float(theta * m_sh), 8),
                                "boundAgo2PerMrna": round(float(db * m_sh), 8),
                                "affinitySource": kd_lbl,
                            }
                        )

        if skip_per_mirna_gene_maps and not include_match_rows:
            for gi, db_tot in gene_bound_fam.items():
                bound_total_by_gi[gi] = bound_total_by_gi.get(gi, 0.0) + db_tot
        else:
            for gi, db_tot in gene_bound_fam.items():
                gn = genes[gi]
                bnd_g = bound_by_gene_mirna.setdefault(gn, {})
                for m_name, m_sh in m_shares:
                    bnd_g[m_name] = bnd_g.get(m_name, 0.0) + db_tot * m_sh
                if need_meta_first:
                    dl_m_tot = gene_lrep_meta.get(gi, 0.0)
                    tx, stype, span_s, u_gs = gene_meta_first[gn]
                    scnt_g = gene_site_cnt_fam[gn]
                    for m_name, m_sh in m_shares:
                        prev_m = meta_by_gene_mirna.get((gn, m_name))
                        if prev_m is None or (dl_m_tot * m_sh) > prev_m[5]:
                            meta_by_gene_mirna[(gn, m_name)] = (fam_display, scnt_g, tx, stype, round(u_gs, 4), dl_m_tot * m_sh)

    # Exact transcript-subpopulation survival summation `S_g = sum_t p_{g,t} * S_{g,t}` + whole-gene bounds
    surv_by_gi = [1.0] * len(genes)
    surv_bounds_by_gi: list[tuple[float, float, float, float, float]] = [(1.0, 1.0, 1.0, 1.0, 0.0)] * len(genes)
    cf_sites_by_gi: dict[int, list[list[Any]]] = {}
    gene_isoform_ambiguous_count = 0
    distant_only_frechet_gene_count = 0
    max_gene_coocc_fw = 0.0
    max_gene_surv_frechet_width = 0.0

    def _eval_partition_survival_for_gene(
        g_sites: list[tuple[int, int]],
        partition_specs: list[tuple[float, list[int]]],
        collect_rep_alloc: bool = False,
        collapse_tx_bucket: bool = False,
    ) -> tuple[float, dict[str, float]]:
        pos_w = math.fsum(wt for wt, _jl in partition_specs)
        unrep_w = max(0.0, 1.0 - pos_w)
        s_acc_loc = unrep_w
        rep_alloc_loc: dict[str, float] = {}
        for w_t, j_list in partition_specs:
            act_items_t: list[tuple[str, int, int, float, float, int, bool]] = []
            rids_t: list[int] = []
            for j_s in j_list:
                rid_g, spos_g = g_sites[j_s]
                rec_g = active_group_records[rid_g]
                z_grp = float(rec_g["s_ka"][spos_g]) * float(rec_g["f_free"])
                if z_grp <= 0.0:
                    continue
                _gn_m, tx_m, us_m, ue_m, _st_m, _ug_m = rec_g["s_meta"][spos_g]
                re_j = float(rec_g["s_raw_eff"][spos_g])
                ugid_j = rid_g if (len(rec_g["m_shares"]) > 1 and ue_m <= 0 and eff_overlap_mode != "independent") else -1
                act_items_t.append((tx_m, us_m, ue_m, re_j, z_grp, ugid_j, True))
                rids_t.append(rid_g)

            s_t, th_list_t = _ec._eval_subpop_survival_and_thetas_from_activities(
                act_items_t,
                overlap_mode=eff_overlap_mode,
                steric_gap_nt=eff_steric_gap_nt,
                survival_formula=eff_survival_formula,
                close_site_mode=eff_close_site_mode,
                collapse_tx_bucket=collapse_tx_bucket,
            )
            s_acc_loc += w_t * s_t
            if collect_rep_alloc:
                loss_t = w_t * (1.0 - s_t)
                if loss_t > 0.0:
                    l_raw_t = 0.0
                    contrib_by_rec_t: dict[int, float] = {}
                    for loc_k, th_j in enumerate(th_list_t):
                        if th_j <= 0.0:
                            continue
                        dl_j = th_j * act_items_t[loc_k][3]
                        l_raw_t += dl_j
                        rk = rids_t[loc_k]
                        contrib_by_rec_t[rk] = contrib_by_rec_t.get(rk, 0.0) + dl_j
                    if l_raw_t > 1e-15:
                        inv_l_raw = loss_t / l_raw_t
                        for rid_g, dl_rec in contrib_by_rec_t.items():
                            frac_rec = dl_rec * inv_l_raw
                            for m_name, m_sh in active_group_records[rid_g]["m_shares"]:
                                rep_alloc_loc[m_name] = rep_alloc_loc.get(m_name, 0.0) + frac_rec * m_sh
        return max(0.0, min(1.0, s_acc_loc)), rep_alloc_loc

    for gi, g_sites in gene_active_sites_by_gi.items():
        gn = genes[gi]
        # Always serialize non-negative binding activities `z_m = K_a * f_free * m_sh` for exact channel parity (`0.0` diff under `point_prediction_only`)
        if not skip_cf_sites and (cf_only_for_genes is None or gn in cf_only_for_genes):
            cf_entries_g: list[list[Any]] = []
            for rid_g, spos_g in g_sites:
                rec_g = active_group_records[rid_g]
                _gn_m, tx_m, us_m, ue_m, _st_m, u_gs_m = rec_g["s_meta"][spos_g]
                re_m = float(rec_g["s_raw_eff"][spos_g])
                f_fr_g = float(rec_g["f_free"])
                ka_g = float(rec_g["s_ka"][spos_g])
                ugid_cf = rid_g if (len(rec_g["m_shares"]) > 1 and ue_m <= 0 and eff_overlap_mode != "independent") else -1
                for m_name, m_sh in rec_g["m_shares"]:
                    z_cf = ka_g * f_fr_g * m_sh
                    cf_entries_g.append([m_name, tx_m, us_m, ue_m, u_gs_m, re_m, z_cf, 1, ugid_cf])
            if cf_entries_g:
                cf_sites_by_gi[gi] = cf_entries_g

        subpop_specs_g: list[tuple[float, list[int]]] = []
        has_explicit_iso_g = utr_isoform_profiles is not None and gn in utr_isoform_profiles
        if gi in kinetic_surv_override_by_gi:
            surv_final = kinetic_surv_override_by_gi[gi]
            rep_frac_by_mirna = kinetic_rep_alloc_by_gi.get(gi, {})
        else:
            if has_explicit_iso_g and utr_isoform_profiles is not None:
                grouped_g: dict[tuple[int, ...], float] = {}
                for iso_e in utr_isoform_profiles[gn]:
                    sh = float(iso_e["expressionShare"])
                    if sh <= 1e-12:
                        continue
                    ret_j: list[int] = []
                    for j_s, (rid_g, spos_g) in enumerate(g_sites):
                        rec_g_s = active_group_records[rid_g]
                        _gn_m, tx_m, us_m, ue_m, _st_m, _ug_m = rec_g_s["s_meta"][spos_g]
                        if _ec._isoform_entry_retains_site(
                            iso_e,
                            us_m,
                            ue_m,
                            tx_m,
                            site_owner_keys=rec_g_s.get("owner_keys"),
                            all_gene_entries=utr_isoform_profiles[gn],
                        ):
                            ret_j.append(j_s)
                    if ret_j:
                        tup_j = tuple(ret_j)
                        grouped_g[tup_j] = grouped_g.get(tup_j, 0.0) + sh
                for tup_j, w_j in grouped_g.items():
                    subpop_specs_g.append((w_j, list(tup_j)))
            else:
                u_g_list = [float(active_group_records[rid_g]["s_air"][spos_g]) for rid_g, spos_g in g_sites]
                if max(u_g_list) - min(u_g_list) <= 1e-9:
                    u0_g = max(0.0, min(1.0, u_g_list[0]))
                    if u0_g > 1e-12:
                        subpop_specs_g.append((u0_g, list(range(len(g_sites)))))
                else:
                    uniq_u_g: list[float] = []
                    for uv in sorted(u_g_list):
                        if uv <= 1e-12:
                            continue
                        if not uniq_u_g or (uv - uniq_u_g[-1]) > 1e-11:
                            uniq_u_g.append(min(1.0, uv))
                    prev_a_g = 0.0
                    for alpha_g in uniq_u_g:
                        w_d = alpha_g - prev_a_g
                        prev_a_g = alpha_g
                        if w_d <= 1e-12:
                            continue
                        idxs_d = [j_s for j_s, uv in enumerate(u_g_list) if uv >= alpha_g - 1e-11]
                        if idxs_d:
                            subpop_specs_g.append((w_d, idxs_d))
            surv_final, rep_frac_by_mirna = _eval_partition_survival_for_gene(
                g_sites,
                subpop_specs_g,
                collect_rep_alloc=not point_prediction_only,
                collapse_tx_bucket=has_explicit_iso_g,
            )
        if not math.isfinite(surv_final):
            all_occupancies_finite = False
            surv_final = 1.0
        surv_by_gi[gi] = surv_final
        if rep_frac_by_mirna:
            rep_by_gene_mirna[gn] = rep_frac_by_mirna

        # Whole-gene multi-site isoform co-occurrence bounds across ALL physical sites (including non-overlapping distant sites!)
        if point_prediction_only or skip_isoform_bounds_and_alloc or has_explicit_iso_g or len(g_sites) < 2:
            surv_bounds_by_gi[gi] = (surv_final, surv_final, surv_final, surv_final, 0.0)
        else:
            u_g_all = [float(active_group_records[rid_g]["s_air"][spos_g]) for rid_g, spos_g in g_sites]
            phys_keys_g: list[tuple[str, int, int]] = []
            loads_g: list[float] = []
            for idx_j, (rid_g, spos_g) in enumerate(g_sites):
                rec_g = active_group_records[rid_g]
                _gn_m, tx_m, us_m, ue_m, _st_m, _ug_m = rec_g["s_meta"][spos_g]
                tx_b = tx_m.split(".", 1)[0] if tx_m else ""
                pk = (tx_b, us_m, ue_m) if ue_m > 0 else (tx_b, -(idx_j + 1), 0)
                phys_keys_g.append(pk)
                loads_g.append(float(rec_g["occ_list"][spos_g]) * float(rec_g["s_raw_eff"][spos_g]))
            disp_specs_g, fw_gene = _ec._build_dispersed_gene_subpopulations(phys_keys_g, u_g_all, loads_g)
            if fw_gene > 1e-6:
                surv_disp, _ = _eval_partition_survival_for_gene(g_sites, disp_specs_g, collect_rep_alloc=False)
                s_lo = min(surv_final, surv_disp)
                s_hi = max(surv_final, surv_disp)
                s_width = s_hi - s_lo
                surv_bounds_by_gi[gi] = (s_lo, s_hi, surv_final, surv_disp, fw_gene)
                if fw_gene > max_gene_coocc_fw:
                    max_gene_coocc_fw = fw_gene
                if gi not in genes_with_overlapping_frechet:
                    distant_only_frechet_gene_count += 1
                if s_width > 1e-6 or fw_gene > 1e-6:
                    gene_isoform_ambiguous_count += 1
                    if s_width > max_gene_surv_frechet_width:
                        max_gene_surv_frechet_width = s_width
            else:
                surv_bounds_by_gi[gi] = (surv_final, surv_final, surv_final, surv_final, 0.0)

    # Apply baseline-calibrated `1 / Z_g^(0)` survival reference even for genes whose active sites were knocked out in State B
    if kinetic_surv_override_by_gi:
        for gi_ov, s_ov in kinetic_surv_override_by_gi.items():
            if gi_ov not in gene_active_sites_by_gi:
                surv_by_gi[gi_ov] = s_ov

    mirna_order = {
        m_name: idx + 1
        for idx, m_name in enumerate(sorted(mirna_weights, key=lambda item: (-mirna_weights[item], item)))
    }
    match_rows: list[dict[str, Any]] = []
    matched_counts_by_mirna_fast: Counter[str] = Counter()
    saturated_genes = 0
    for gi, gn in enumerate(genes):
        st = mrna_profile[gn]
        vc = int(st["virtual_count"])
        surv = surv_by_gi[gi]
        st["continuous_surviving_fraction"] = surv
        st["survival_bounds"] = surv_bounds_by_gi[gi]
        if gi in cf_sites_by_gi:
            st["counterfactual_sites"] = cf_sites_by_gi[gi]
        st["repression_sum"] = float(vc) * (1.0 - surv)
        scale_u = float(max(1, vc))
        if gn in rep_by_gene_mirna:
            st["repression_by_mirna"] = {
                m_k: val * scale_u for m_k, val in rep_by_gene_mirna[gn].items() if val > 0.0
            }
        bnd_map = bound_by_gene_mirna.get(gn)
        raw_bnd_fast = bound_total_by_gi.get(gi, 0.0)
        if bnd_map:
            raw_bnd_sum = math.fsum(bnd_map.values())
            st["bound_ago2_per_mrna"] = raw_bnd_sum
            st["bound_ago2_by_mirna"] = {m_k: val for m_k, val in bnd_map.items() if val > 0.0}
        elif raw_bnd_fast > 0.0:
            st["bound_ago2_per_mrna"] = raw_bnd_fast
        if vc > 0 and (bnd_map or raw_bnd_fast > 0.0):
            tot_bnd_frac = min(0.99, math.fsum(bnd_map.values()) if bnd_map else raw_bnd_fast)
            b_int = min(vc, int(round(vc * tot_bnd_frac)))
            st["matched"] = b_int
            st["remaining"] = vc - b_int
            if b_int > 0 and st["remaining"] <= 0:
                saturated_genes += 1
            if b_int > 0 and not point_prediction_only and not skip_isoform_bounds_and_alloc:
                alloc_m = _ec.largest_remainder_counts(bnd_map, b_int, min_positive=False)
                if not include_match_rows:
                    for m_k, cnt_m in alloc_m.items():
                        if cnt_m > 0:
                            matched_counts_by_mirna_fast[m_k] += int(cnt_m)
                else:
                    mids = st.get("molecule_ids") or []
                    mol_cursor = 0
                    for m_k, cnt_m in sorted(alloc_m.items(), key=lambda item: (-item[1], item[0])):
                        if cnt_m <= 0:
                            continue
                        matched_counts_by_mirna_fast[m_k] += int(cnt_m)
                        fam_d, scnt_d, tx_d, stype_d, u_d, _ = meta_by_gene_mirna.get(
                            (gn, m_k), ("", 1, "", "", 1.0, 0.0)
                        )
                        cand_stub = _ec.TargetCandidate(
                            gene_symbol=gn,
                            targetscan_family=fam_d,
                            context_score=None,
                            context_score_percentile=None,
                            weighted_context_score=None,
                            weighted_context_score_percentile=None,
                            prediction_rank=1,
                            site_count=scnt_d,
                            representative_transcript_id=tx_d,
                            site_type_summary=stype_d,
                            utr_span="",
                            mean_isoform_ratio=u_d,
                        )
                        for _ in range(cnt_m):
                            mol_rank = (int(mids[mol_cursor]) + 1) if mol_cursor < len(mids) else gene_ranks[gn]
                            mol_cursor += 1
                            match_rows.append(
                                _ec.match_row(mirna_order.get(m_k, 1), m_k, cand_stub, mol_rank, gene_ranks)
                            )

    eff_accessible_loaded = total_loaded_risc_frac - total_sequestered_risc_frac
    unmatched_est = int(
        round(
            max(0.0, total_free_risc_frac if use_target_dep else (eff_accessible_loaded - total_bound_risc_frac))
            * float(max_mrna_molecules)
        )
    )
    all_finite_verified = (
        all_occupancies_finite
        and math.isfinite(max_conservation_err)
        and math.isfinite(total_bound_risc_frac)
        and math.isfinite(total_free_risc_frac)
        and (
            not isinstance(mrna_steady_state_max_residual, (int, float))
            or math.isfinite(float(mrna_steady_state_max_residual))
        )
        and all(all(math.isfinite(th) for th in comp["thetas"]) for comp in coupled_components)
    )
    mass_converged = (all_finite_verified and max_conservation_err <= 1e-13) if use_target_dep else "not_applicable"
    if mrna_steady_state_applicable:
        mrna_ss_converged_out: bool | str = bool(
            all_finite_verified
            and isinstance(mrna_steady_state_max_residual, (int, float))
            and float(mrna_steady_state_max_residual) <= 1e-12
        )
        mrna_ss_err_out: float | str = (
            float(f"{float(mrna_steady_state_max_residual):.3e}")
            if isinstance(mrna_steady_state_max_residual, (int, float)) and math.isfinite(float(mrna_steady_state_max_residual))
            else math.inf
        )
    else:
        mrna_ss_converged_out = "not_applicable"
        mrna_ss_err_out = "not_applicable"
    if use_target_dep:
        coupled_sys_converged: bool | str = bool(
            mass_converged is True and mrna_ss_converged_out in {True, "not_applicable"}
        )
    else:
        coupled_sys_converged = "not_applicable"
    if gene_isoform_ambiguous_count > 0 and isoform_cooccurrence_summary_mode == "uniform_single_population":
        isoform_cooccurrence_summary_mode = "cooccurrence_unknown_marginals"
    adopted_kd_prov_map = {
        gn_p: {
            "biochemicalKdSiteEntries": int(cnts_p[0]),
            "contextFallbackSiteEntries": int(cnts_p[1]),
            "allAdoptedSitesHaveBiochemicalKd": bool(cnts_p[0] > 0 and cnts_p[1] == 0),
        }
        for gn_p, cnts_p in adopted_kd_counts_by_gene.items()
    }
    diagnostics = {
        "matching_mode": mode_name,
        "loading_competition": use_loading_comp,
        "target_depletion": use_target_dep,
        "site_overlap_mode": eff_overlap_mode,
        "apoAgo2TurnoverRatio": round(tau_turn, 4),
        "unmeasuredTotalAgo2SensitivityRange": unmeasured_total_ago2_sensitivity,
        "continuousSurvivalFormula": eff_survival_formula,
        "coupledKineticCalibrationMode": eff_cal_mode if eff_survival_formula == "coupled_steady_state_kinetic" else "not_applicable",
        "postBindingEfficacyMode": eff_post_binding_mode,
        "closeSiteInteractionMode": eff_close_site_mode,
        "stericExclusionGapNt": eff_steric_gap_nt,
        "unindexedGuideBackgroundSinkCapacity": round(bg_sink_cap, 6),
        "unindexedGuideBackgroundSinkMode": bg_sink_mode,
        "cdsDecoyDemandFraction": round(max(0.0, float(cds_decoy_demand_fraction)), 6),
        "nonconservedSeedSpongeFraction": round(max(0.0, float(nonconserved_seed_sponge_fraction)), 6),
        "tdmdSusceptibleSites": tdmd_susceptible_sites_found,
        "tdmdAttenuatedGuides": tdmd_attenuated_guides,
        "coupledKineticMrnaIterations": coupled_kinetic_mrna_iters,
        "biochemicalPredictedLnKdSiteEntries": biochem_kd_site_entries,
        "contextScoreFallbackSiteEntries": context_fallback_site_entries,
        "rank_coupling_beta": "not_applicable",
        "repression_mode": rep_mode_label,
        "requested_active_mirna_fraction": round(req_active_frac, 6),
        "realized_active_mirna_fraction": round(f_eff, 6),
        "active_mirna_fraction_capped": active_frac_capped,
        "proposals": solver_steps_total,
        "rejections": 0,
        "unmatched_mirna_molecules": unmatched_est,
        "blocking_pairs_checked": 0,
        "blocking_pairs": 0,
        "saturated_genes": saturated_genes,
        "loadedAgo2PerMrna": round(total_loaded_risc_frac, 8),
        "sequesteredAgo2PerMrna": round(total_sequestered_risc_frac, 8),
        "boundAgo2PerMrna": round(total_bound_risc_frac, 8),
        "backgroundSinkBoundAgo2PerMrna": round(total_bg_sink_bound_frac, 8),
        "unindexedBackgroundBoundAgo2PerMrna": round(total_bg_sink_bound_frac, 8),
        "freeAgo2PerMrna": round(total_free_risc_frac, 8),
        "massConservationApplicable": bool(use_target_dep),
        "massConservationConverged": mass_converged,
        "massConservationMaxError": (
            (float(f"{max_conservation_err:.3e}") if math.isfinite(max_conservation_err) else math.inf)
            if use_target_dep
            else "not_applicable"
        ),
        "mrnaSteadyStateApplicable": mrna_steady_state_applicable,
        "mrnaSteadyStateConverged": mrna_ss_converged_out,
        "mrnaSteadyStateMaxResidual": mrna_ss_err_out,
        "coupledSystemConverged": coupled_sys_converged,
        "allOccupanciesAndResidualsFinite": all_finite_verified,
        "solverNumericalGuaranteeScope": "log_domain_scaled_transfer_matrix_all_finite_verified",
        "coupledSolverIterations": coupled_outer_iterations,
        "isoformCooccurrenceMode": isoform_cooccurrence_summary_mode,
        "overlappingSiteFrechetUnidentifiableCount": frechet_unidentifiable_comp_count,
        "frechetUnidentifiableComponentCount": frechet_unidentifiable_comp_count + distant_only_frechet_gene_count,
        "maxFrechetCooccurrenceWidth": round(max(max_frechet_width, max_gene_coocc_fw), 6),
        "geneIsoformCooccurrenceAmbiguousCount": gene_isoform_ambiguous_count,
        "maxGeneSurvivalFrechetWidth": round(max_gene_surv_frechet_width, 6),
        "activePhysicalSiteCount": active_physical_site_entries,
        "competitiveSharedLociCount": shared_loci_count,
        "partialOverlapComponentCount": partial_overlap_comp_count,
        "ago2PoolCoverageSummary": ago2_pool_coverage_summary,
        "perGuideAgo2PerMrna": per_guide_conservation,
        "_baseline_subpop_cal_out": baseline_subpop_cal_out,
        "_adopted_kd_prov_map": adopted_kd_prov_map,
        "_adopted_site_details_by_gene": adopted_site_details_by_gene if collect_adopted_site_details else None,
        "_surviving_isoform_shares_by_gene": surviving_isoform_shares_by_gene if surviving_isoform_shares_by_gene else None,
        "_matched_counts_by_mirna_fast": matched_counts_by_mirna_fast,
    }
    if include_coupled_snapshot:
        diagnostics["_coupled_solver_snapshot"] = {
            "genes": genes,
            "g2i": g2i,
            "m_conc_list": m_conc_list,
            "m_conc_ss_by_gi": m_conc_ss_by_gi,
            "active_group_records": active_group_records,
            "coupled_components": coupled_components,
            "eff_overlap_mode": eff_overlap_mode,
            "eff_steric_gap_nt": eff_steric_gap_nt,
            "eff_survival_formula": eff_survival_formula,
            "eff_cal_mode": eff_cal_mode,
            "is_baseline_state": is_baseline_state,
            "eff_close_site_mode": eff_close_site_mode,
            "kinetic_subpop_table": kinetic_subpop_table_snap,
            "bg_sink_cap": bg_sink_cap,
            "_dose_re_solver": _dose_re_solver_fn,
        }
    return match_rows, no_target_mirnas, diagnostics, continuous_active_by_mirna


def simulate_expression_profile(
    conn: sqlite3.Connection,
    *,
    profile_id: int,
    input_type: str,
    mirna_weights: dict[str, float],
    matching_mode: str,
    max_mirna_molecules: int,
    max_mrna_molecules: int,
    active_mirna_fraction: float,
    repression_strength: float = DEFAULT_REPRESSION_STRENGTH,
    repression_mode: str = DEFAULT_REPRESSION_MODE,
    rank_coupling_beta: float = DEFAULT_RANK_COUPLING_BETA,
    ago2_pool_mode: str = DEFAULT_AGO2_POOL_MODE,
    seed: int = 1,
    baseline_tpm: dict[str, float] | None = None,
    raw_mirna_weights: dict[str, float] | None = None,
    target_accessible_fractions: dict[str, float] | None = None,
    continuous_survival_formula: str = DEFAULT_CONTINUOUS_SURVIVAL_FORMULA,
    coupled_kinetic_calibration_mode: str = DEFAULT_COUPLED_KINETIC_CALIBRATION_MODE,
    is_baseline_state: bool = False,
    baseline_subpop_calibration_by_gene: dict[str, dict[str, Any]] | None = None,
    close_site_interaction_mode: str = DEFAULT_CLOSE_SITE_INTERACTION_MODE,
    steric_exclusion_gap_nt: int | None = None,
    unindexed_guide_background_sink: float | None = None,
    unindexed_guide_background_sink_mode: str = DEFAULT_BACKGROUND_SINK_MODE,
    gene_isoform_ratios: dict[str, float] | None = None,
    utr_isoform_profiles: dict[str, list[dict[str, Any]]] | None = None,
    site_isoform_ratios: dict[str, dict[str, float]] | None = None,
    base_mirna_weight_sum: float | None = None,
    site_overlap_mode: str | None = None,
    extra_candidates_by_mirna: dict[str, list[TargetCandidate]] | None = None,
    extra_sites_by_mirna: dict[str, list[tuple[str, str, int, int, str, float, float, float]]] | None = None,
    replace_db_for_mirnas: set[str] | None = None,
    fixed_loaded_risc_by_mirna: dict[str, float] | None = None,
    observed_cellular_occupancy_measured: bool = False,
    post_binding_efficacy_mode: str = DEFAULT_POST_BINDING_EFFICACY_MODE,
    masked_target_mirnas: set[str] | None = None,
    masked_site_keys: set[tuple[str, str, int, int]] | None = None,
    physical_site_affinity_bound_mode: str = "adopted",
    physical_site_affinity_overrides: dict[tuple[str, str, int, int], tuple[float, float | None]] | None = None,
    include_coupled_snapshot: bool = False,
    only_coupled_snapshot: bool = False,
    collect_adopted_site_details: bool = False,
    include_match_rows: bool = True,
    point_prediction_only: bool = False,
    skip_cf_sites: bool = False,
    cf_only_for_genes: set[str] | None = None,
    skip_isoform_bounds_and_alloc: bool = False,
    skip_per_mirna_gene_maps: bool = False,
    auto_scan_utr_sequences: bool = True,
    apo_ago2_turnover_ratio: float = DEFAULT_APO_AGO2_TURNOVER_RATIO,
    cds_decoy_demand_fraction: float = 0.0,
    nonconserved_seed_sponge_fraction: float = 0.0,
    precomputed_mrna_profile_and_ranks: tuple[dict[str, dict[str, Any]], dict[str, int]] | None = None,
    tissue_code: str | None = None,
    local_accessibility_mode: str = "off",
    cds_sponge_overlap_mode: str = "non_overlapping_r07",
    initial_f_free_by_guide: dict[str, float] | None = None,
    _skip_initial_solve_for_compiler: bool = False,
) -> dict[str, Any]:
    HAS_NUMPY, np = _ec.HAS_NUMPY, _ec.np
    _ = input_type  # virtual pool sizes are governed uniformly by max_mirna_molecules & max_mrna_molecules
    _ec.check_cooperative_cancel()
    eff_replace_db_mirnas: set[str] | None = None
    if replace_db_for_mirnas or masked_target_mirnas:
        eff_replace_db_mirnas = set(replace_db_for_mirnas or ()) | set(masked_target_mirnas or ())
    if utr_isoform_profiles is not None:
        utr_isoform_profiles = _ec.parse_utr_isoform_profiles(utr_isoform_profiles)
    if site_isoform_ratios is not None:
        site_isoform_ratios = _ec.parse_site_isoform_ratios(site_isoform_ratios)
    beta = _ec.parse_rank_coupling_beta(rank_coupling_beta)
    rep_mode = _ec.parse_repression_mode(repression_mode)
    pool_mode = _ec.parse_ago2_pool_mode(ago2_pool_mode)
    has_positive_mirna = any(float(val) > 0 for val in mirna_weights.values())
    is_cont_mode = matching_mode in {
        "continuous_langmuir",
        "loading_competition_only",
        "target_depletion_only",
        "no_competition",
    }
    if has_positive_mirna:
        mirna_counts = _ec.largest_remainder_counts(mirna_weights, max_mirna_molecules, min_positive=False)
        if is_cont_mode and pool_mode == "proportional":
            active_target = max(1, int(math.ceil(sum(mirna_counts.values()) * active_mirna_fraction)))
            active_alloc = _ec.largest_remainder_counts(mirna_weights, active_target, min_positive=False)
            mirna_stream = []
            active_stream = []
            if target_accessible_fractions:
                active_counts = Counter(
                    {
                        m_k: int(round(c_v * max(0.0, min(1.0, float(target_accessible_fractions.get(m_k, 1.0))))))
                        for m_k, c_v in active_alloc.items()
                    }
                )
            else:
                active_counts = Counter(active_alloc)
        else:
            mirna_stream = _ec.ranked_molecule_stream(mirna_counts, _ec.stable_seed("mirna_stream", seed))
            if pool_mode == "proportional":
                active_target = max(1, int(math.ceil(sum(mirna_counts.values()) * active_mirna_fraction)))
                active_alloc = _ec.largest_remainder_counts(mirna_weights, active_target, min_positive=False)
                active_stream_loaded = _ec.ranked_molecule_stream(active_alloc, _ec.stable_seed("mirna_stream", seed))
            else:
                active_stream_loaded = _ec.active_mirna_stream(mirna_stream, active_mirna_fraction)
            if target_accessible_fractions:
                loaded_cnt_tmp = Counter(active_stream_loaded)
                allowed_cnt: dict[str, int] = {}
                for m_k, c_v in loaded_cnt_tmp.items():
                    af = max(0.0, min(1.0, float(target_accessible_fractions.get(m_k, 1.0))))
                    allowed_cnt[m_k] = int(round(c_v * af))
                seen_m_cnt: Counter[str] = Counter()
                active_stream = []
                for m_k in active_stream_loaded:
                    if seen_m_cnt[m_k] < allowed_cnt.get(m_k, 0):
                        active_stream.append(m_k)
                        seen_m_cnt[m_k] += 1
            else:
                active_stream = active_stream_loaded
            active_counts = Counter(active_stream)
    else:
        mirna_counts = {}
        mirna_stream = []
        active_stream = []
        active_counts = Counter()

    if precomputed_mrna_profile_and_ranks is not None:
        mrna_profile, gene_ranks = precomputed_mrna_profile_and_ranks
    elif baseline_tpm is None:
        mrna_profile, gene_ranks = _ec.load_mrna_profile(
            conn, profile_id, max_mrna_molecules, seed=seed, include_molecule_stream=(not is_cont_mode)
        )
    else:
        mrna_profile, gene_ranks = _ec.build_mrna_profile_from_weights(
            baseline_tpm, max_mrna_molecules, seed=seed, include_molecule_stream=(not is_cont_mode)
        )

    continuous_active_by_mirna: dict[str, float] | None = None
    coupled_solver_snapshot: dict[str, Any] | None = None
    baseline_subpop_cal_out: dict[str, dict[str, Any]] | None = None
    adopted_kd_prov_map: dict[str, dict[str, Any]] = {}
    adopted_site_details_out: dict[str, list[dict[str, Any]]] | None = None
    surviving_iso_shares_out: dict[str, list[float]] | None = None
    eff_extra_cands_by_m = {k_ec: list(v_ec) for k_ec, v_ec in extra_candidates_by_mirna.items()} if extra_candidates_by_mirna else {}
    eff_extra_sites_by_m = {k_es: list(v_es) for k_es, v_es in extra_sites_by_mirna.items()} if extra_sites_by_mirna else {}
    if auto_scan_utr_sequences and utr_isoform_profiles is not None:
        expr_genes_sim = {g_s for g_s, st_s in mrna_profile.items() if float(st_s.get("original_tpm") or 0.0) > 0.0}
        has_seq_sim = any(
            str(e_u.get("sequence") or "")
            for gk_u, el_u in utr_isoform_profiles.items()
            if gk_u in expr_genes_sim
            for e_u in el_u
        )
        if has_seq_sim:
            sb_sim = _ec._get_db_binding_site_bundle(conn)
            if sb_sim.get("has_sites") and any(
                str(e_u.get("sequence") or "") and not isinstance(e_u.get("verifiedPhysicalDbSitesByOwner"), dict)
                for el_u in utr_isoform_profiles.values()
                for e_u in el_u
            ):
                utr_isoform_profiles = {gk_u: [dict(e_u) for e_u in el_u] for gk_u, el_u in utr_isoform_profiles.items()}
                synth_meta_sim = {
                    gk_u: {"classObjects": [dict(e_u, classIndex=i_u) for i_u, e_u in enumerate(el_u)]}
                    for gk_u, el_u in utr_isoform_profiles.items()
                    if any(str(e_u.get("sequence") or "") for e_u in el_u)
                }
                _ec._annotate_verified_db_sites_on_utr_profiles(conn, sb_sim, utr_isoform_profiles, synth_meta_sim)
            for m_sc, w_sc in sorted(mirna_weights.items()):
                if float(w_sc) <= 0.0:
                    continue
                if eff_replace_db_mirnas and m_sc in eff_replace_db_mirnas and masked_target_mirnas and m_sc in masked_target_mirnas:
                    continue
                if extra_sites_by_mirna is not None and m_sc in extra_sites_by_mirna:
                    continue
                sc_c_m, sc_s_m = _ec._auto_scan_utr_profiles_for_guide(
                    conn,
                    sb_sim,
                    m_sc,
                    utr_isoform_profiles,
                    expr_genes_sim,
                    gene_isoform_ratios=gene_isoform_ratios,
                    site_isoform_ratios=site_isoform_ratios,
                    masked_site_keys=masked_site_keys,
                    physical_site_affinity_overrides=physical_site_affinity_overrides,
                )
                if sc_c_m and (extra_candidates_by_mirna is None or m_sc not in extra_candidates_by_mirna):
                    eff_extra_cands_by_m.setdefault(m_sc, []).extend(sc_c_m)
                if sc_s_m:
                    eff_extra_sites_by_m.setdefault(m_sc, []).extend(sc_s_m)
    extra_candidates_by_mirna = eff_extra_cands_by_m if eff_extra_cands_by_m else extra_candidates_by_mirna
    extra_sites_by_mirna = eff_extra_sites_by_m if eff_extra_sites_by_m else extra_sites_by_mirna

    matched_counts_by_mirna_cont: Counter[str] | None = None
    continuous_modes = {
        "continuous_langmuir": (True, True),
        "loading_competition_only": (True, False),
        "target_depletion_only": (False, True),
        "no_competition": (False, False),
    }
    if matching_mode in continuous_modes:
        load_comp_flag, targ_dep_flag = continuous_modes[matching_mode]
        match_rows, no_target_mirnas, matching_diagnostics, continuous_active_by_mirna = (
            _ec.run_continuous_langmuir_simulation(
                conn,
                mirna_weights,
                mrna_profile,
                gene_ranks,
                max_mirna_molecules=max_mirna_molecules,
                max_mrna_molecules=max_mrna_molecules,
                active_mirna_fraction=active_mirna_fraction,
                repression_strength=repression_strength,
                loading_competition=load_comp_flag,
                target_depletion=targ_dep_flag,
                site_overlap_mode=site_overlap_mode,
                mode_label=matching_mode,
                base_mirna_weight_sum=base_mirna_weight_sum,
                raw_mirna_weights=raw_mirna_weights,
                target_accessible_fractions=target_accessible_fractions,
                continuous_survival_formula=continuous_survival_formula,
                coupled_kinetic_calibration_mode=coupled_kinetic_calibration_mode,
                is_baseline_state=is_baseline_state,
                baseline_subpop_calibration_by_gene=baseline_subpop_calibration_by_gene,
                close_site_interaction_mode=close_site_interaction_mode,
                steric_exclusion_gap_nt=steric_exclusion_gap_nt,
                unindexed_guide_background_sink=unindexed_guide_background_sink,
                unindexed_guide_background_sink_mode=unindexed_guide_background_sink_mode,
                gene_isoform_ratios=gene_isoform_ratios,
                utr_isoform_profiles=utr_isoform_profiles,
                site_isoform_ratios=site_isoform_ratios,
                extra_sites_by_mirna=extra_sites_by_mirna,
                replace_db_for_mirnas=replace_db_for_mirnas,
                fixed_loaded_risc_by_mirna=fixed_loaded_risc_by_mirna,
                observed_cellular_occupancy_measured=observed_cellular_occupancy_measured,
                post_binding_efficacy_mode=post_binding_efficacy_mode,
                masked_target_mirnas=masked_target_mirnas,
                masked_site_keys=masked_site_keys,
                physical_site_affinity_bound_mode=physical_site_affinity_bound_mode,
                physical_site_affinity_overrides=physical_site_affinity_overrides,
                include_coupled_snapshot=(include_coupled_snapshot or only_coupled_snapshot),
                only_coupled_snapshot=only_coupled_snapshot,
                collect_adopted_site_details=collect_adopted_site_details,
                include_match_rows=include_match_rows,
                point_prediction_only=point_prediction_only,
                skip_cf_sites=skip_cf_sites,
                cf_only_for_genes=cf_only_for_genes,
                skip_isoform_bounds_and_alloc=skip_isoform_bounds_and_alloc,
                skip_per_mirna_gene_maps=skip_per_mirna_gene_maps,
                input_type=input_type,
                apo_ago2_turnover_ratio=apo_ago2_turnover_ratio,
                cds_decoy_demand_fraction=cds_decoy_demand_fraction,
                nonconserved_seed_sponge_fraction=nonconserved_seed_sponge_fraction,
                tissue_code=tissue_code,
                local_accessibility_mode=local_accessibility_mode,
                cds_sponge_overlap_mode=cds_sponge_overlap_mode,
                initial_f_free_by_guide=initial_f_free_by_guide,
                _skip_initial_solve_for_compiler=_skip_initial_solve_for_compiler,
            )
        )
        coupled_solver_snapshot = matching_diagnostics.pop("_coupled_solver_snapshot", None)
        if only_coupled_snapshot:
            return {"_coupled_solver_snapshot": coupled_solver_snapshot}
        baseline_subpop_cal_out = matching_diagnostics.pop("_baseline_subpop_cal_out", None)
        adopted_kd_prov_map = matching_diagnostics.pop("_adopted_kd_prov_map", None) or {}
        adopted_site_details_out = matching_diagnostics.pop("_adopted_site_details_by_gene", None)
        surviving_iso_shares_out = matching_diagnostics.pop("_surviving_isoform_shares_by_gene", None)
        matched_counts_by_mirna_cont = matching_diagnostics.pop("_matched_counts_by_mirna_fast", None)
    elif matching_mode == "stable_da":
        match_rows, no_target_mirnas, matching_diagnostics = _ec.run_stable_da_matching(
            conn,
            active_stream,
            mirna_weights,
            mrna_profile,
            gene_ranks,
            rank_coupling_beta=beta,
            repression_strength=repression_strength,
            repression_mode=rep_mode,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
            extra_candidates_by_mirna=extra_candidates_by_mirna,
            replace_db_for_mirnas=eff_replace_db_mirnas,
            masked_target_mirnas=masked_target_mirnas,
            masked_site_keys=masked_site_keys,
            physical_site_affinity_overrides=physical_site_affinity_overrides,
        )
    else:
        match_rows, no_target_mirnas, matching_diagnostics = _ec.run_greedy_matching(
            conn,
            active_stream,
            mrna_profile,
            gene_ranks,
            rank_coupling_beta=beta,
            repression_strength=repression_strength,
            repression_mode=rep_mode,
            gene_isoform_ratios=gene_isoform_ratios,
            utr_isoform_profiles=utr_isoform_profiles,
            site_isoform_ratios=site_isoform_ratios,
            extra_candidates_by_mirna=extra_candidates_by_mirna,
            replace_db_for_mirnas=eff_replace_db_mirnas,
            masked_target_mirnas=masked_target_mirnas,
            masked_site_keys=masked_site_keys,
            physical_site_affinity_overrides=physical_site_affinity_overrides,
        )

    if matching_mode not in continuous_modes:
        disc_by_gene_m: dict[str, Counter[str]] = {}
        for mrow in match_rows:
            disc_by_gene_m.setdefault(str(mrow["Gene_Symbol"]), Counter())[str(mrow["miRNA"])] += 1
        for gsym, st in mrna_profile.items():
            vc_g = int(st["virtual_count"])
            mc_map = disc_by_gene_m.get(gsym)
            if vc_g > 0 and mc_map:
                st["bound_ago2_per_mrna"] = int(st["matched"]) / float(vc_g)
                st["bound_ago2_by_mirna"] = {mk: cnt / float(vc_g) for mk, cnt in sorted(mc_map.items()) if cnt > 0}
            else:
                st["bound_ago2_per_mrna"] = 0.0
                st["bound_ago2_by_mirna"] = {}

    matched_counts_by_mirna: Counter[str] = (
        matched_counts_by_mirna_cont
        if (matching_mode in continuous_modes and matched_counts_by_mirna_cont is not None)
        else Counter(str(r["miRNA"]) for r in match_rows)
    )
    expressed_mrna_genes = {g for g, st in mrna_profile.items() if int(st["virtual_count"]) > 0}
    coverage_by_mirna = (
        {}
        if (point_prediction_only or skip_isoform_bounds_and_alloc)
        else _ec.classify_mirna_db_coverage(conn, list(mirna_weights.keys()), expressed_mrna_genes)
    )

    # Populate AGO2 pool coverage summary on discrete modes as well when absent
    if "ago2PoolCoverageSummary" not in matching_diagnostics:
        site_bundle_d = _ec._get_db_binding_site_bundle(conn)
        d_tot_w = math.fsum(max(0.0, float(v)) for v in mirna_weights.values() if float(v) > 0.0) or 1.0
        dw_gs = dw_ff = dw_pu = dw_un = 0.0
        dc_gs = dc_ff = dc_pu = dc_un = 0
        for mk, wv in mirna_weights.items():
            wf = max(0.0, float(wv))
            if wf <= 0.0:
                continue
            cov_m = coverage_by_mirna.get(mk, {})
            st_m = cov_m.get("status", "no_seed_family")
            if st_m in {"db_unindexed_family", "no_seed_family"}:
                dw_un += wf
                dc_un += 1
            elif st_m == "predicted_targets_unexpressed":
                dw_pu += wf
                dc_pu += 1
            elif site_bundle_d.get("has_guide_sites") and mk in site_bundle_d["by_guide"]:
                dw_gs += wf
                dc_gs += 1
            else:
                dw_ff += wf
                dc_ff += 1
        d_gs_pct = round(100.0 * dw_gs / d_tot_w, 4)
        d_ff_pct = round(100.0 * dw_ff / d_tot_w, 4)
        d_pu_pct = round(100.0 * dw_pu / d_tot_w, 4)
        d_un_pct = round(100.0 * dw_un / d_tot_w, 4)
        matching_diagnostics["ago2PoolCoverageSummary"] = {
            "guideSpecificCoveredGuides": dc_gs,
            "familyFallbackCoveredGuides": dc_ff,
            "predictedTargetsUnexpressedGuides": dc_pu,
            "unindexedNoSiteGuides": dc_un,
            "guideSpecificCoveredWeightPct": d_gs_pct,
            "familyFallbackCoveredWeightPct": d_ff_pct,
            "predictedTargetsUnexpressedWeightPct": d_pu_pct,
            "unindexedNoSiteWeightPct": d_un_pct,
            "directGuideIndexedSharePct": d_gs_pct,
            "familyFallbackIndexedSharePct": d_ff_pct,
            "predictedTargetsUnexpressedSharePct": d_pu_pct,
            "unindexedNoSiteSharePct": d_un_pct,
            "sub200CpmGuideCount": 0,
            "sub200CpmRawSharePct": None,
            "sub200CpmCalibratedWeightPct": None,
            "below200CpmRawSharePct": None,
            "below200CpmCalibratedSharePct": None,
        }

    warnings: list[str] = []
    if matching_diagnostics.get("massConservationConverged") is False:
        warnings.append(
            "Coupled AGO2 mass-conservation solver did not reach <= 1e-13 tolerance "
            f"(max residual = {matching_diagnostics.get('massConservationMaxError')}, "
            f"iterations = {matching_diagnostics.get('coupledSolverIterations')})."
        )
    if matching_diagnostics.get("mrnaSteadyStateConverged") is False:
        warnings.append(
            "Coupled steady-state mRNA kinetic solver did not reach <= 1e-12 tolerance "
            f"(max residual = {matching_diagnostics.get('mrnaSteadyStateMaxResidual')}, "
            f"iterations = {matching_diagnostics.get('coupledKineticMrnaIterations')})."
        )
    if no_target_mirnas:
        unindexed_list = sorted(
            m for m in no_target_mirnas if coverage_by_mirna.get(m, {}).get("status") in {"db_unindexed_family", "no_seed_family"}
        )
        unexpressed_list = sorted(
            m for m in no_target_mirnas if coverage_by_mirna.get(m, {}).get("status") == "predicted_targets_unexpressed"
        )
        if unindexed_list:
            warnings.append(
                f"TargetScan conserved reference DB has no target prediction records [db_unindexed_family] for {len(unindexed_list)} active miRNA(s): "
                + ", ".join(unindexed_list[:15])
                + (" ..." if len(unindexed_list) > 15 else "")
            )
        if unexpressed_list:
            warnings.append(
                f"Predicted TargetScan target genes had zero virtual molecules in this sample [predicted_targets_unexpressed] for {len(unexpressed_list)} active miRNA(s): "
                + ", ".join(unexpressed_list[:15])
                + (" ..." if len(unexpressed_list) > 15 else "")
            )

    expression_rows, expression_summary = _ec.calculate_matched_expression_rows(
        mrna_profile,
        repression_strength=repression_strength,
        repression_mode=rep_mode,
    )

    normalized_rows = []
    for mirna in sorted(mirna_weights, key=lambda item: (-mirna_weights[item], item)):
        cov = coverage_by_mirna.get(
            mirna,
            {"families": [], "db_target_count": 0, "expressed_target_count": 0, "status": "no_seed_family"},
        )
        raw_val = raw_mirna_weights.get(mirna, mirna_weights[mirna]) if raw_mirna_weights is not None else mirna_weights[mirna]
        custom_direct_genes_m = {
            str(c_ex.gene_symbol)
            for c_ex in ((extra_candidates_by_mirna or {}).get(mirna) or ())
            if str(c_ex.gene_symbol) in expressed_mrna_genes
        } | {
            str(s_ex[0])
            for s_ex in ((extra_sites_by_mirna or {}).get(mirna) or ())
            if str(s_ex[0]) in expressed_mrna_genes
        }
        eff_cov_status_m = (
            "custom_fasta_direct_targets_adopted"
            if (cov["status"] in {"db_unindexed_family", "no_seed_family"} and custom_direct_genes_m)
            else cov["status"]
        )
        eff_expr_t_cnt_m = max(int(cov["expressed_target_count"]), len(custom_direct_genes_m))
        normalized_rows.append(
            {
                "miRNA": mirna,
                "raw_input_expression": raw_val,
                "input_expression": mirna_weights[mirna],
                "virtual_molecules": mirna_counts.get(mirna, 0),
                "active_virtual_molecules": active_counts.get(mirna, 0),
                "matched_virtual_molecules": matched_counts_by_mirna.get(mirna, 0),
                "targetscan_family": ";".join(cov["families"]),
                "db_target_count": cov["db_target_count"],
                "db_target_coverage_status": cov["status"],
                "expressed_target_count": eff_expr_t_cnt_m,
                "target_coverage_status": eff_cov_status_m,
            }
        )

    repression_by_gene_mirna: dict[str, dict[str, float]] = {
        gene: {m: round(float(val), 10) for m, val in sorted(st.get("repression_by_mirna", {}).items()) if float(val) > 0}
        for gene, st in mrna_profile.items()
        if st.get("repression_by_mirna")
    }
    bound_ago2_by_gene: dict[str, float] = {
        gene: round(float(st.get("bound_ago2_per_mrna", 0.0)), 12)
        for gene, st in mrna_profile.items()
        if float(st.get("bound_ago2_per_mrna", 0.0)) > 0.0
    }
    bound_ago2_by_gene_mirna: dict[str, dict[str, float]] = {
        gene: {
            m: round(float(val), 12)
            for m, val in sorted(st.get("bound_ago2_by_mirna", {}).items())
            if float(val) > 0.0
        }
        for gene, st in mrna_profile.items()
        if st.get("bound_ago2_by_mirna")
    }
    counterfactual_gene_state: dict[str, list[list[Any]]] = {
        gene: st["counterfactual_sites"]
        for gene, st in mrna_profile.items()
        if st.get("counterfactual_sites")
    }
    survival_bounds_by_gene: dict[str, list[float]] = {
        gene: [round(float(x), 12) for x in st["survival_bounds"]]
        for gene, st in mrna_profile.items()
        if st.get("survival_bounds") is not None and float(st["survival_bounds"][4]) > 1e-6
    }
    survival_factor_by_gene: dict[str, float] = {
        gene: round(
            float(
                st["continuous_surviving_fraction"]
                if st.get("continuous_surviving_fraction") is not None
                else max(0.0, 1.0 - float(st.get("repression_sum", 0.0)) / float(max(1, int(st.get("virtual_count", 1)))))
            ),
            12,
        )
        for gene, st in mrna_profile.items()
    }
    total_mirna_virtual = sum(mirna_counts.values())
    return {
        "warnings": warnings,
        "mirna_counts": mirna_counts,
        "active_counts_by_mirna": dict(active_counts),
        "continuous_active_by_mirna": continuous_active_by_mirna,
        "matched_counts_by_mirna": dict(matched_counts_by_mirna),
        "coverage_by_mirna": coverage_by_mirna,
        "mrna_profile": mrna_profile,
        "gene_ranks": gene_ranks,
        "match_rows": match_rows,
        "expression_rows": expression_rows,
        "normalized_rows": normalized_rows,
        "matching_diagnostics": matching_diagnostics,
        "matched_state_map": _ec.expression_map(expression_rows, "matched_state_tpm"),
        "matched_counts_by_gene": {
            str(row["Gene_Symbol"]): int(row["matched_molecules"]) for row in expression_rows
        },
        "repression_sums_by_gene": {
            str(row["Gene_Symbol"]): float(row["effective_repression_sum"]) for row in expression_rows
        },
        "repression_by_gene_mirna": repression_by_gene_mirna,
        "bound_ago2_by_gene": bound_ago2_by_gene,
        "bound_ago2_by_gene_mirna": bound_ago2_by_gene_mirna,
        "counterfactual_gene_state": counterfactual_gene_state,
        "survival_bounds_by_gene": survival_bounds_by_gene,
        "per_guide_equilibrium": matching_diagnostics.get("perGuideAgo2PerMrna", {}),
        "_coupled_solver_snapshot": coupled_solver_snapshot,
        "baseline_subpop_calibration_by_gene": baseline_subpop_cal_out,
        "adopted_site_kd_provenance_by_gene": adopted_kd_prov_map,
        "adopted_site_details_by_gene": adopted_site_details_out,
        "surviving_isoform_shares_by_gene": surviving_iso_shares_out,
        "ago2_pool_coverage_summary": matching_diagnostics.get("ago2PoolCoverageSummary"),
        "survival_factor": survival_factor_by_gene,
        "summary": {
            "mirnaVirtualMolecules": total_mirna_virtual,
            "activeMirnaFraction": active_mirna_fraction,
            "activeMirnaMolecules": len(active_stream),
            "ago2PoolMode": pool_mode,
            "stoichiometryRatio": round(total_mirna_virtual / max(1, max_mrna_molecules), 8),
            "activeStoichiometryRatio": round(len(active_stream) / max(1, max_mrna_molecules), 8),
            "repressionStrength": expression_summary["repressionStrength"],
            "repressionMode": rep_mode,
            "rankCouplingBeta": beta,
            "referenceGenes": len(mrna_profile),
            "mrnaVirtualMolecules": max_mrna_molecules,
            "matchedPairs": len(match_rows) if include_match_rows else int(sum(matched_counts_by_mirna.values())),
            "genesWithMatches": sum(1 for state in mrna_profile.values() if int(state["matched"]) > 0),
            "predictionCoveredInputMirnas": sum(
                1 for v in coverage_by_mirna.values() if int(v["db_target_count"]) > 0
            ),
            "dbUnindexedInputMirnas": sum(
                1 for v in coverage_by_mirna.values() if int(v["db_target_count"]) == 0
            ),
            "sampleUnexpressedTargetInputMirnas": sum(
                1 for v in coverage_by_mirna.values() if v["status"] == "predicted_targets_unexpressed"
            ),
            "originalTpmTotal": round(expression_summary["originalTpmTotal"], 8),
            "originalVirtualMrnaMolecules": int(expression_summary["originalVirtualMrnaMolecules"]),
            "correctedVirtualMrnaMolecules": round(expression_summary["matchedVirtualMrnaMolecules"], 8),
        },
    }


from mirage_core.coupled_transcriptome_compiler import (
    compile_coupled_transcriptome_solver,
    solve_dose_grid_lfc_from_coupled_snapshot,
)
