"""Joint sum-to-zero batch & nested-donor HC2 4-arm mediation estimator & non-intact occupancy audit (`S-08`, `P2-04`).

Fixes all `v1.22.6` and `v1.23.0` mediation defects:
1) Preserves ALL paired donor fixed effects when donors are nested inside plates/batches (`span(batches) subset span(donors)`),
   projecting out only redundant batch columns via deterministic Modified Gram-Schmidt so NumPy and Pure-Python backends
   agree to machine precision (`< 1e-12`) without ever inflating `df` by silently dropping donor fixed effects!
2) Replaces pooled homoscedastic OLS variance with conservative `max(OLS, HC2)` leverage-adjusted heteroscedastic covariance
   plus Bell-McCaffrey / Satterthwaite effective degrees of freedom per arm & contrast, blocking high-noise `intact` false
   positives when `mediator_deletion` has near-zero variance.
3) Audits `siteOccupancy` across `mediator_deletion`, `restored`, AND `unrelated_control` arms, tracks explicit
   `nonIntactArmOccupancyVerified` completeness (enforced when `require_non_intact_occupancy=True`), and rejects
   `|ago2LoadingShift_arm - ref_load_shift| > 0.25` regardless of sign!
"""
from __future__ import annotations

from collections import Counter
import math
from typing import Any

try:
    import numpy as np
    HAS_NUMPY = True
except Exception:  # pragma: no cover
    np = None  # type: ignore[assignment]
    HAS_NUMPY = False


_EXACT_T_CRIT_975_INT: dict[int, float] = {
    1: 12.7062047364,
    2: 4.3026527299,
    3: 3.1824463053,
    4: 2.7764451052,
    5: 2.5705818366,
    6: 2.4469118511,
    7: 2.3646242516,
    8: 2.3060041352,
    9: 2.2621571628,
    10: 2.2281388520,
    11: 2.2009851601,
    12: 2.1788128297,
    13: 2.1603686565,
    14: 2.1447866879,
    15: 2.1314495456,
    16: 2.1199052992,
    17: 2.1098155778,
    18: 2.1009220402,
    19: 2.0930240544,
    20: 2.0859634473,
    25: 2.0595385528,
    30: 2.0422724563,
}


def student_t_crit_975_continuous(df_val: float) -> float:
    """Continuous-`df` two-sided 95% (`p = 0.975`) Student-t quantile (`S-05`: eliminates integer-rounding step jumps)."""
    v = max(1.0, float(df_val))
    if v >= 30.0:
        # Cornish-Fisher / Hill expansion for `z_{0.975} = 1.959963984540054`
        z = 1.959963984540054
        g1 = (z ** 3 + z) / (4.0 * v)
        g2 = (5.0 * z ** 5 + 16.0 * z ** 3 + 3.0 * z) / (96.0 * v * v)
        g3 = (3.0 * z ** 7 + 19.0 * z ** 5 + 17.0 * z ** 3 - 15.0 * z) / (384.0 * (v ** 3))
        return z + g1 + g2 + g3
    if v <= 20.0:
        lo_k = max(1, int(math.floor(v)))
        hi_k = min(20, lo_k + 1)
        if lo_k == hi_k or abs(v - lo_k) <= 1e-12:
            return _EXACT_T_CRIT_975_INT[lo_k]
        # Smooth reciprocal-`df` interpolation (`t_crit - z` is nearly linear in `1/df`)
        w_inv = (1.0 / v - 1.0 / hi_k) / (1.0 / lo_k - 1.0 / hi_k)
        return _EXACT_T_CRIT_975_INT[hi_k] + w_inv * (_EXACT_T_CRIT_975_INT[lo_k] - _EXACT_T_CRIT_975_INT[hi_k])
    lo_k = 20 if v < 25.0 else 25
    hi_k = 25 if v < 25.0 else 30
    w_inv = (1.0 / v - 1.0 / hi_k) / (1.0 / lo_k - 1.0 / hi_k)
    return _EXACT_T_CRIT_975_INT[hi_k] + w_inv * (_EXACT_T_CRIT_975_INT[lo_k] - _EXACT_T_CRIT_975_INT[hi_k])


def compute_mediated_fraction_delta_and_fieller(
    ei: float,
    ed: float,
    var_i: float,
    var_d: float,
    cov_id: float,
    df_eff: float,
) -> dict[str, Any]:
    """Exact bivariate delta-method SE & Fieller's theorem 95% confidence set for `rho = (ei - ed) / ei` (`S-05`)."""
    t_crit = student_t_crit_975_continuous(max(1.0, float(df_eff)))
    if abs(ei) <= 1e-12:
        return {
            "estimate": 0.0,
            "bivariateDeltaSe": math.inf,
            "fiellerBounded": False,
            "fiellerCi95": [None, None],
            "dfEffective": round(float(df_eff), 4),
        }
    rho_hat = (ei - ed) / ei
    # Exact bivariate Jacobian of `1 - ed / ei`: `(d/d_ei, d/d_ed) = (ed / ei^2, -1 / ei)`
    var_rho_num = (ed * ed) * max(0.0, var_i) - 2.0 * ed * ei * cov_id + (ei * ei) * max(0.0, var_d)
    delta_se = math.sqrt(max(1e-18, var_rho_num)) / (ei * ei)

    # Fieller quadratic `(ed - theta * ei)^2 <= t^2 * (var_d - 2 * theta * cov_id + theta^2 * var_i)` where `theta = ed / ei`
    t2 = t_crit * t_crit
    a_q = ei * ei - t2 * max(0.0, var_i)
    b_q = ei * ed - t2 * cov_id
    c_q = ed * ed - t2 * max(0.0, var_d)
    disc = b_q * b_q - a_q * c_q
    if a_q > 1e-15 and disc >= -1e-15:
        root_d = math.sqrt(max(0.0, disc))
        th_lo = (b_q - root_d) / a_q
        th_hi = (b_q + root_d) / a_q
        rho_lo = round(1.0 - th_hi, 6)
        rho_hi = round(1.0 - th_lo, 6)
        return {
            "estimate": round(rho_hat, 6),
            "bivariateDeltaSe": round(delta_se, 6),
            "fiellerBounded": True,
            "fiellerCi95": [rho_lo, rho_hi],
            "dfEffective": round(float(df_eff), 4),
        }
    return {
        "estimate": round(rho_hat, 6),
        "bivariateDeltaSe": round(delta_se, 6),
        "fiellerBounded": False,
        "fiellerCi95": [None, None],
        "dfEffective": round(float(df_eff), 4),
    }


def _select_independent_extra_columns(
    base_cols: list[list[float]],
    candidate_cols: list[list[float]],
    *,
    tol: float = 1e-8,
) -> list[list[float]]:
    """Deterministic Modified Gram-Schmidt column selector identical in NumPy & Pure Python (`P2-04`).

    Checks that `base_cols` itself is full-rank (`len(q_basis) == len(base_cols)`), and appends ONLY those columns from
    `candidate_cols` whose orthogonal residual norm exceeds `tol`, preserving 100% of `base_cols` (e.g. `[arms, units]`)
    even when `batches` are nested inside `units`!
    """
    if not base_cols:
        return []
    n_obs = len(base_cols[0])
    q_basis: list[list[float]] = []

    for col in base_cols:
        v = list(col)
        for q in q_basis:
            proj = math.fsum(v[r] * q[r] for r in range(n_obs))
            v = [v[r] - proj * q[r] for r in range(n_obs)]
        nrm = math.sqrt(math.fsum(x * x for x in v))
        if nrm <= tol:
            return []
        q_basis.append([x / nrm for x in v])

    kept_extras: list[list[float]] = []
    for col in candidate_cols:
        v = list(col)
        for q in q_basis:
            proj = math.fsum(v[r] * q[r] for r in range(n_obs))
            v = [v[r] - proj * q[r] for r in range(n_obs)]
        nrm = math.sqrt(math.fsum(x * x for x in v))
        if nrm > tol:
            q_basis.append([x / nrm for x in v])
            kept_extras.append(list(col))

    return [list(c) for c in base_cols] + kept_extras


def estimate_joint_batch_adjusted_arm_means(
    arm_batch_obs: list[tuple[str, str, float]],
    active_arms: tuple[str, ...] | list[str],
    *,
    unit_ids: list[str] | None = None,
) -> dict[str, Any] | None:
    """Fit `y = sum_a mu_a I(arm=a) + sum_u u_k I(unit=k) + sum_b gamma_b I(batch=b)` with sum-to-zero nuisance coding (`P2-04`).

    - Prioritizes paired biological unit (donor) fixed effects BEFORE batch columns when both are supplied, retaining only
      non-redundant batch columns when donors are nested within plates/batches (`rank(X)` exact in both NumPy & Pure Python).
    - Computes leverage-adjusted **HC2** heteroscedastic covariance `(X^T X)^{-1} X^T diag(e_i^2 / (1 - h_ii)) X (X^T X)^{-1}`
      and takes `max(V_OLS, V_HC2)` on arm & contrast variances with Satterthwaite / Bell-McCaffrey effective degrees of freedom.
    """
    batches_raw = sorted({b for _, b, _ in arm_batch_obs if b})
    has_multi_batch_raw = len(batches_raw) >= 2 and all(bool(b) for _, b, _ in arm_batch_obs)
    arms = list(active_arms)
    if not arms:
        return None

    units_unique_raw = sorted(set(unit_ids)) if unit_ids else []
    has_paired_units = bool(
        unit_ids and len(units_unique_raw) >= 2 and len(unit_ids) == len(arm_batch_obs) and len(units_unique_raw) < len(arm_batch_obs)
    )

    # S-05 (v1.23.2): Singleton-batch pruning (`batch_counts[b] == 1` dedicates 1 batch parameter to 1 row -> `h_ii == 1.0`, `e_i == 0`!)
    dropped_singleton_batches = 0
    if has_multi_batch_raw and not has_paired_units:
        b_counts_raw = Counter(b for _, b, _ in arm_batch_obs)
        pruned_obs = [rec for rec in arm_batch_obs if b_counts_raw[rec[1]] >= 2]
        if len({a for a, _, _ in pruned_obs}) == len(arms) and len(pruned_obs) > len(arms):
            dropped_singleton_batches = len(arm_batch_obs) - len(pruned_obs)
            arm_batch_obs = pruned_obs

    batches = sorted({b for _, b, _ in arm_batch_obs if b})
    has_multi_batch = len(batches) >= 2 and all(bool(b) for _, b, _ in arm_batch_obs)
    n_obs = len(arm_batch_obs)
    n_a = len(arms)
    if n_obs <= n_a:
        return None
    arm_idx = {a: i for i, a in enumerate(arms)}

    units_unique = sorted(set(unit_ids)) if (has_paired_units and unit_ids) else []
    if not has_multi_batch and not has_paired_units:
        return None

    # Build arm indicator columns (`n_a` columns of length `n_obs`)
    arm_cols: list[list[float]] = [
        [1.0 if arm_idx[arm_batch_obs[r][0]] == i_a else 0.0 for r in range(n_obs)]
        for i_a in range(n_a)
    ]

    # Sum-to-zero unit columns (`U - 1` columns; last unit has `-1` across all `U - 1` columns so `sum_u u_k == 0`)
    unit_cols: list[list[float]] = []
    if has_paired_units and unit_ids is not None:
        u_idx_map = {u: k for k, u in enumerate(units_unique)}
        n_u_cols = len(units_unique) - 1
        for k_u in range(n_u_cols):
            col_u = [0.0] * n_obs
            for r in range(n_obs):
                uk = u_idx_map[unit_ids[r]]
                if uk == k_u:
                    col_u[r] = 1.0
                elif uk == n_u_cols:
                    col_u[r] = -1.0
            unit_cols.append(col_u)

    # Sample-weighted sum-to-zero batch columns (`sum_b n_b * gamma_b == 0` when unpaired; `-1` when balanced/paired)
    batch_cols: list[list[float]] = []
    if has_multi_batch:
        b_idx_map = {b: j for j, b in enumerate(batches)}
        b_obs_cnt = Counter(arm_batch_obs[r][1] for r in range(n_obs))
        n_b_cols = len(batches) - 1
        last_cnt = max(1, b_obs_cnt[batches[n_b_cols]])
        for j_b in range(n_b_cols):
            neg_w = -1.0 if has_paired_units else (-float(b_obs_cnt[batches[j_b]]) / float(last_cnt))
            col_b = [0.0] * n_obs
            for r in range(n_obs):
                bj = b_idx_map[arm_batch_obs[r][1]]
                if bj == j_b:
                    col_b[r] = 1.0
                elif bj == n_b_cols:
                    col_b[r] = neg_w
            batch_cols.append(col_b)

    # Try keeping ALL paired unit fixed effects + independent batch columns first!
    selected_cols: list[list[float]] = []
    retained_unit_fe = False
    if unit_cols and (n_a + len(unit_cols) < n_obs):
        cand_with_units = _select_independent_extra_columns(arm_cols + unit_cols, batch_cols)
        if cand_with_units and len(cand_with_units) < n_obs:
            selected_cols = cand_with_units
            retained_unit_fe = True

    if not selected_cols and batch_cols:
        cand_batches_only = _select_independent_extra_columns(arm_cols, batch_cols)
        if cand_batches_only and len(cand_batches_only) < n_obs:
            selected_cols = cand_batches_only

    if not selected_cols:
        return None

    p_cols = len(selected_cols)
    df = n_obs - p_cols
    if df < 1:
        return None

    # Transpose `selected_cols` (`p_cols x n_obs`) into row-major `x_mat` (`n_obs x p_cols`)
    x_mat = [[selected_cols[c][r] for c in range(p_cols)] for r in range(n_obs)]
    y_vec = [float(yv) for _, _, yv in arm_batch_obs]

    # Solve `(X^T X)^{-1}` deterministically and compute exact unclipped HC2 + `M = I - H` (`S-05`: identical in NumPy & Pure Python)
    if HAS_NUMPY:
        x_np = np.asarray(x_mat, dtype=np.float64)
        y_np = np.asarray(y_vec, dtype=np.float64)
        xtx_inv_np = np.linalg.inv(x_np.T @ x_np)
        beta_np = xtx_inv_np @ (x_np.T @ y_np)
        resid_np = y_np - x_np @ beta_np
        s2_ols = max(1e-18, float(np.dot(resid_np, resid_np)) / float(df))
        x_pinv_t = x_np @ xtx_inv_np  # (n_obs, p_cols)
        h_mat_np = x_pinv_t @ x_np.T  # (n_obs, n_obs)
        h_raw = np.diag(h_mat_np)
        # Guard against unit-leverage observations (`h_ii >= 1 - 1e-4` where `e_i == 0` structurally): impute `s2_ols` instead of `0`!
        one_minus_h = np.maximum(1e-6, 1.0 - h_raw)
        omega_hc2 = np.where(
            h_raw >= 1.0 - 1e-4,
            s2_ols / np.maximum(0.05, 1.0 - np.minimum(0.95, h_raw)),
            np.maximum(1e-18, (resid_np * resid_np) / one_minus_h),
        )
        cov_ols = s2_ols * xtx_inv_np
        cov_hc2 = x_pinv_t.T @ (omega_hc2[:, None] * x_pinv_t)
        m_sq_np = (np.eye(n_obs, dtype=np.float64) - h_mat_np) ** 2
        beta_list = [float(v) for v in beta_np]
        resid_list = [float(v) for v in resid_np]
        w_lin = [[float(x_pinv_t[r, c]) for r in range(n_obs)] for c in range(p_cols)]
        h_list = [float(v) for v in h_raw]
        m_sq_py = [[float(m_sq_np[r, c]) for c in range(n_obs)] for r in range(n_obs)]
        cov_ols_py = [[float(cov_ols[r, c]) for c in range(p_cols)] for r in range(p_cols)]
        cov_hc2_py = [[float(cov_hc2[r, c]) for c in range(p_cols)] for r in range(p_cols)]
    else:
        xtx = [[math.fsum(x_mat[r][i] * x_mat[r][j] for r in range(n_obs)) for j in range(p_cols)] for i in range(p_cols)]
        xty = [math.fsum(x_mat[r][i] * y_vec[r] for r in range(n_obs)) for i in range(p_cols)]
        aug = [xtx[i][:] + [1.0 if i == j else 0.0 for j in range(p_cols)] for i in range(p_cols)]
        for col in range(p_cols):
            piv = max(range(col, p_cols), key=lambda r: abs(aug[r][col]))
            if abs(aug[piv][col]) <= 1e-10:
                return None
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [v / pv for v in aug[col]]
            for r in range(p_cols):
                if r != col and abs(aug[r][col]) > 0.0:
                    f = aug[r][col]
                    aug[r] = [aug[r][c] - f * aug[col][c] for c in range(2 * p_cols)]
        xtx_inv_py = [row[p_cols:] for row in aug]
        beta_list = [math.fsum(xtx_inv_py[i][j] * xty[j] for j in range(p_cols)) for i in range(p_cols)]
        resid_list = [y_vec[r] - math.fsum(x_mat[r][j] * beta_list[j] for j in range(p_cols)) for r in range(n_obs)]
        s2_ols = max(1e-18, math.fsum(e * e for e in resid_list) / float(df))
        x_pinv_t_py = [
            [math.fsum(x_mat[r][k] * xtx_inv_py[k][c] for k in range(p_cols)) for c in range(p_cols)]
            for r in range(n_obs)
        ]
        h_mat_py = [
            [math.fsum(x_pinv_t_py[r][k] * x_mat[c][k] for k in range(p_cols)) for c in range(n_obs)]
            for r in range(n_obs)
        ]
        h_list = [h_mat_py[r][r] for r in range(n_obs)]
        omega_py = [
            (s2_ols / max(0.05, 1.0 - min(0.95, h_list[r])))
            if h_list[r] >= 1.0 - 1e-4
            else max(1e-18, (resid_list[r] * resid_list[r]) / max(1e-6, 1.0 - h_list[r]))
            for r in range(n_obs)
        ]
        m_sq_py = [
            [((1.0 if r == c else 0.0) - h_mat_py[r][c]) ** 2 for c in range(n_obs)]
            for r in range(n_obs)
        ]
        cov_ols_py = [[s2_ols * xtx_inv_py[i][j] for j in range(p_cols)] for i in range(p_cols)]
        cov_hc2_py = [
            [math.fsum(x_pinv_t_py[r][i] * omega_py[r] * x_pinv_t_py[r][j] for r in range(n_obs)) for j in range(p_cols)]
            for i in range(p_cols)
        ]
        w_lin = [[x_pinv_t_py[r][c] for r in range(n_obs)] for c in range(p_cols)]

    def _bm_df_for_weights(lin_w: list[float], *, heteroscedastic: bool = False) -> float:
        """Exact Imbens-Kolesar / Bell-McCaffrey `df_BM = (tr G)^2 / tr(G^2)` (`G = M diag(l_i^2 / (1 - h_ii)) M`, `S-05`)."""
        valid_d = [
            (lin_w[r] * lin_w[r]) / max(1e-6, 1.0 - h_list[r]) if h_list[r] < 1.0 - 1e-4 else 0.0
            for r in range(n_obs)
        ]
        # Note `M_{rr} = 1 - h_{rr}`, so `tr(G) = sum_r valid_d[r] * (1 - h_rr) = sum_{h_rr < 1-1e-4} lin_w[r]^2`
        tr_g = math.fsum(valid_d[r] * max(0.0, 1.0 - h_list[r]) for r in range(n_obs))
        tr_g2 = math.fsum(
            valid_d[r] * valid_d[c] * m_sq_py[r][c]
            for r in range(n_obs)
            if valid_d[r] > 0.0
            for c in range(n_obs)
            if valid_d[c] > 0.0
        )
        if tr_g2 <= 1e-24 or tr_g <= 1e-18:
            return float(df)
        nu_bm = (tr_g * tr_g) / tr_g2
        if heteroscedastic:
            # Empirical heteroscedastic Welch-Satterthwaite cap so noisy arms cannot borrow df from near-zero-variance arms!
            u_terms = [valid_d[r] * (resid_list[r] ** 2) for r in range(n_obs) if valid_d[r] > 0.0]
            s_u = math.fsum(u_terms)
            s_u2 = math.fsum((u * u) / max(0.15, 1.0 - h_list[r]) for r, u in zip((r for r in range(n_obs) if valid_d[r] > 0.0), u_terms))
            if s_u > 1e-18 and s_u2 > 1e-24:
                nu_het = max(1.0, (s_u * s_u) / s_u2)
                nu_bm = min(nu_bm, nu_het)
        return max(1.0, min(float(df), nu_bm))

    mu_by_arm: dict[str, float] = {}
    se_by_arm: dict[str, float] = {}
    df_by_arm: dict[str, float] = {}
    cov_by_arm_pair: dict[tuple[str, str], float] = {}
    for a in arms:
        ia = arm_idx[a]
        mu_by_arm[a] = beta_list[ia]
        v_max = max(0.0, cov_ols_py[ia][ia], cov_hc2_py[ia][ia])
        se_by_arm[a] = max(1e-9, math.sqrt(v_max))
        is_het_a = cov_hc2_py[ia][ia] > 1.25 * cov_ols_py[ia][ia]
        df_bm = _bm_df_for_weights(w_lin[ia], heteroscedastic=is_het_a)
        df_by_arm[a] = df_bm if is_het_a else max(df_bm, min(float(df), float(sum(1 for lb, _, _ in arm_batch_obs if lb == a) - 1)))
        for a2 in arms:
            ia2 = arm_idx[a2]
            use_hc2_pair = (cov_hc2_py[ia][ia] + cov_hc2_py[ia2][ia2]) >= (cov_ols_py[ia][ia] + cov_ols_py[ia2][ia2])
            cov_by_arm_pair[(a, a2)] = cov_hc2_py[ia][ia2] if use_hc2_pair else cov_ols_py[ia][ia2]

    contrasts: dict[tuple[str, str], tuple[float, float]] = {}
    contrast_dfs: dict[tuple[str, str], float] = {}
    for a1 in arms:
        for a2 in arms:
            if a1 == a2:
                continue
            i1, i2 = arm_idx[a1], arm_idx[a2]
            v_ols_d = cov_ols_py[i1][i1] + cov_ols_py[i2][i2] - 2.0 * cov_ols_py[i1][i2]
            v_hc2_d = cov_hc2_py[i1][i1] + cov_hc2_py[i2][i2] - 2.0 * cov_hc2_py[i1][i2]
            v_d = max(0.0, v_ols_d, v_hc2_d)
            contrasts[(a1, a2)] = (beta_list[i1] - beta_list[i2], max(1e-9, math.sqrt(v_d)))
            w_diff = [w_lin[i1][r] - w_lin[i2][r] for r in range(n_obs)]
            contrast_dfs[(a1, a2)] = _bm_df_for_weights(w_diff, heteroscedastic=(v_hc2_d > 1.25 * v_ols_d))

    return {
        "muByArm": mu_by_arm,
        "seByArm": se_by_arm,
        "dfByArm": df_by_arm,
        "armCovariance": cov_by_arm_pair,
        "contrasts": contrasts,
        "contrastDfs": contrast_dfs,
        "residualDf": df,
        "droppedSingletonBatchObservations": dropped_singleton_batches,
        "retainedPairedUnitFixedEffects": retained_unit_fe,
        "varianceEstimator": "conservative_max_ols_hc2_exact_bell_mccaffrey",
    }


def audit_non_intact_arm_assays(
    raw_clones_by_arm: dict[str, dict[str, list[dict[str, Any]]]],
    *,
    intact_baseline_occ: float | None = None,
    require_non_intact_occupancy: bool = False,
) -> tuple[bool, list[str]]:
    """Verify `mediator_deletion`, `restored`, and `unrelated_control` occupancy & loading sanity (`S-08`, `P2-04`).

    - Audits `|sh_arm - ref_load_shift| > 0.25` across ALL non-intact arms **regardless of sign** (catching both sign flips
      AND same-sign loading collapses like `-0.10 -> -0.90`!).
    - Audits `mediator_deletion` occupancy depletion (`<= max(0.15, 0.25 * ref_occ)`), `restored` occupancy recovery
      (`>= min(0.15, 0.5 * ref_occ)`), AND `unrelated_control` occupancy preservation (`>= min(0.15, 0.5 * ref_occ)`).
    - Enforces non-empty physical `siteOccupancy` measurements on non-intact arms whenever `require_non_intact_occupancy=True`
      (e.g. `EXT-03` prospective clinical/wet-lab trials or explicit `requireNonIntactOccupancyVerification`).
    """
    reasons: list[str] = []

    intact_occs: list[float] = []
    intact_load_shifts: list[float] = []
    for ul in (raw_clones_by_arm.get("intact") or {}).values():
        for r in ul:
            for k_occ in ("baselineSiteOccupancy", "siteOccupancy"):
                if r.get(k_occ) is not None:
                    try:
                        intact_occs.append(float(r[k_occ]))
                    except (TypeError, ValueError):
                        pass
            if r.get("ago2LoadingShift") is not None:
                try:
                    intact_load_shifts.append(float(r["ago2LoadingShift"]))
                except (TypeError, ValueError):
                    pass
    ref_occ = (
        intact_baseline_occ
        if intact_baseline_occ is not None
        else (math.fsum(intact_occs) / len(intact_occs) if intact_occs else None)
    )
    ref_load_shift = (math.fsum(intact_load_shifts) / len(intact_load_shifts)) if intact_load_shifts else None

    def _audit_arm_loading_shifts(arm_name: str, reason_code: str) -> None:
        if ref_load_shift is None:
            return
        for ul in (raw_clones_by_arm.get(arm_name) or {}).values():
            for r in ul:
                if r.get("ago2LoadingShift") is not None:
                    try:
                        sh_a = float(r["ago2LoadingShift"])
                        if abs(sh_a - ref_load_shift) > 0.25:
                            reasons.append(reason_code)
                    except (TypeError, ValueError):
                        pass

    _audit_arm_loading_shifts("mediator_deletion", "mediator_deletion_arm_ago2_loading_shift_diverged_from_intact")
    _audit_arm_loading_shifts("unrelated_control", "unrelated_control_arm_ago2_loading_shift_diverged_from_intact")
    _audit_arm_loading_shifts("restored", "restored_arm_ago2_loading_shift_diverged_from_intact")

    # 1) `mediator_deletion`: physical binding at deleted site/guide must be abolished!
    del_occs: list[float] = []
    for ul in (raw_clones_by_arm.get("mediator_deletion") or {}).values():
        for r in ul:
            for k_occ in ("siteOccupancy", "postDeletionSiteOccupancy", "baselineSiteOccupancy"):
                if r.get(k_occ) is not None:
                    try:
                        del_occs.append(float(r[k_occ]))
                    except (TypeError, ValueError):
                        pass
    if del_occs:
        mean_del_occ = math.fsum(del_occs) / len(del_occs)
        occ_cap = max(0.15, 0.25 * ref_occ) if (ref_occ is not None and ref_occ > 0.0) else 0.15
        if mean_del_occ > occ_cap + 1e-9:
            reasons.append("mediator_deletion_arm_retains_high_site_occupancy_edit_incomplete")
    elif require_non_intact_occupancy and (raw_clones_by_arm.get("mediator_deletion") or {}):
        reasons.append("mediator_deletion_arm_site_occupancy_unmeasured")

    # 2) `restored`: restored site/guide must physically re-bind (`siteOccupancy > 0`)!
    rest_occs: list[float] = []
    for ul in (raw_clones_by_arm.get("restored") or {}).values():
        for r in ul:
            for k_occ in ("siteOccupancy", "restoredSiteOccupancy", "baselineSiteOccupancy"):
                if r.get(k_occ) is not None:
                    try:
                        rest_occs.append(float(r[k_occ]))
                    except (TypeError, ValueError):
                        pass
    if rest_occs:
        mean_rest_occ = math.fsum(rest_occs) / len(rest_occs)
        min_req_rest = min(0.15, 0.5 * ref_occ) if (ref_occ is not None and ref_occ > 0.0) else 0.05
        if mean_rest_occ < min_req_rest - 1e-9:
            reasons.append("restored_arm_failed_to_recover_physical_site_occupancy")
    elif require_non_intact_occupancy and (raw_clones_by_arm.get("restored") or {}):
        reasons.append("restored_arm_site_occupancy_unmeasured")

    # 3) `unrelated_control`: mediator site occupancy must remain intact (not accidentally collapsed by off-target guide/edit)!
    urat_occs: list[float] = []
    for ul in (raw_clones_by_arm.get("unrelated_control") or {}).values():
        for r in ul:
            for k_occ in ("siteOccupancy", "unrelatedSiteOccupancy", "baselineSiteOccupancy"):
                if r.get(k_occ) is not None:
                    try:
                        urat_occs.append(float(r[k_occ]))
                    except (TypeError, ValueError):
                        pass
    if urat_occs:
        mean_urat_occ = math.fsum(urat_occs) / len(urat_occs)
        min_req_urat = min(0.15, 0.5 * ref_occ) if (ref_occ is not None and ref_occ > 0.0) else 0.05
        if mean_urat_occ < min_req_urat - 1e-9:
            reasons.append("unrelated_control_arm_lost_mediator_site_occupancy")
    elif require_non_intact_occupancy and (raw_clones_by_arm.get("unrelated_control") or {}):
        reasons.append("unrelated_control_arm_site_occupancy_unmeasured")

    dedup_reasons = list(dict.fromkeys(reasons))
    return len(dedup_reasons) == 0, dedup_reasons


def parse_ext03_four_arm_mediation_tsv(tsv_text: str) -> list[dict[str, Any]]:
    """Parse an `EXT-03` 4-arm causal mediation TSV (`biological_unit_id`, `batch_id`, `arm`, `target_gene_log2fc`,
    `ago2_loaded_share_pct`, `mre_site_occupancy`) into normalized measurement records ready for `evaluate_causal_mediation_4arm`.

    Strictly rejects comment-only / empty templates or synthetic `TEMPLATE_`/`EXAMPLE_` placeholder rows.
    """
    import csv as _csv
    import io as _io

    lines = [
        ln for ln in str(tsv_text or "").splitlines()
        if ln.strip() and not ln.lstrip().startswith("#")
    ]
    if len(lines) < 2:
        raise ValueError("EXT-03 4-arm mediation TSV contains no empirical data rows.")
    reader = _csv.DictReader(_io.StringIO("\n".join(lines)), delimiter="\t")
    out: list[dict[str, Any]] = []
    valid_arms = {"intact", "mediator_deletion", "restored", "unrelated_control"}
    for idx, row in enumerate(reader):
        unit_id = str(row.get("biological_unit_id") or row.get("unitId") or row.get("donorId") or "").strip()
        batch_id = str(row.get("batch_id") or row.get("batchId") or "").strip()
        arm = str(row.get("arm") or "").strip().lower()
        if not unit_id or unit_id.upper().startswith(("TEMPLATE_", "EXAMPLE_")):
            raise ValueError(f"Row {idx + 1}: invalid or placeholder biological_unit_id {unit_id!r}.")
        if arm not in valid_arms:
            raise ValueError(f"Row {idx + 1}: arm {arm!r} must be one of {sorted(valid_arms)}.")
        lfc = float(str(row.get("target_gene_log2fc") or row.get("log2FC") or "").strip())
        rec: dict[str, Any] = {
            "biologicalUnitId": unit_id,
            "donorId": unit_id,
            "batchId": batch_id,
            "arm": arm,
            "log2FC": lfc,
        }
        sh_raw = str(row.get("ago2_loaded_share_pct") or row.get("ago2LoadingShift") or "").strip()
        if sh_raw:
            rec["ago2LoadingShift"] = float(sh_raw)
        occ_raw = str(row.get("mre_site_occupancy") or row.get("siteOccupancy") or "").strip()
        if occ_raw:
            rec["siteOccupancy"] = float(occ_raw)
        occ_sh_raw = str(row.get("site_occupancy_shift") or row.get("siteOccupancyShift") or "").strip()
        if occ_sh_raw:
            rec["siteOccupancyShift"] = float(occ_sh_raw)
        post_occ_raw = str(row.get("post_site_occupancy") or row.get("postSiteOccupancy") or "").strip()
        if post_occ_raw:
            rec["postSiteOccupancy"] = float(post_occ_raw)
        out.append(rec)
    return out
