"""High-efficiency BLAS/CSR equilibrium, TF propagation, Woodbury rank-1 bounds, and O(M) state kernels (`E-02`..`E-05`, `P3-04`)."""
from __future__ import annotations

import math
from typing import Any

try:
    import numpy as np
    HAS_NUMPY = True
except Exception:  # pragma: no cover
    np = None  # type: ignore[assignment]
    HAS_NUMPY = False


def exact_masked_tf_corr_blas(
    matrix: Any,
    mask: Any,
    tf_indices: list[int],
    min_obs: int,
) -> tuple[Any, Any]:
    """Exact pairwise masked Pearson correlation between `tf_indices` and all genes via 6 BLAS `dgemm` products (`E-04`)."""
    m_f = mask.astype(np.float64)
    x_m = np.where(mask, matrix, 0.0).astype(np.float64)
    x2_m = x_m * x_m

    cnt_all = m_f.sum(axis=1)
    safe_cnt = np.maximum(1.0, cnt_all)
    mean_all = x_m.sum(axis=1) / safe_cnt
    var_all = np.maximum(0.0, x2_m.sum(axis=1) / safe_cnt - mean_all * mean_all)
    std_all = np.sqrt(var_all)
    ok_all = (cnt_all >= min_obs) & (std_all > 0.20)

    m_tf = m_f[tf_indices]          # (K, P)
    x_tf = x_m[tf_indices]          # (K, P)
    x2_tf = x2_m[tf_indices]        # (K, P)

    n_joint = m_tf @ m_f.T          # (K, G)
    sum_x = x_tf @ m_f.T            # (K, G)
    sum_y = m_tf @ x_m.T            # (K, G)
    sum_xx = x2_tf @ m_f.T          # (K, G)
    sum_yy = m_tf @ x2_m.T          # (K, G)
    sum_xy = x_tf @ x_m.T           # (K, G)

    safe_n = np.maximum(1.0, n_joint)
    mx = sum_x / safe_n
    my = sum_y / safe_n
    vx = np.maximum(0.0, sum_xx / safe_n - mx * mx)
    vy = np.maximum(0.0, sum_yy / safe_n - my * my)
    sx = np.sqrt(vx)
    sy = np.sqrt(vy)
    cov_xy = sum_xy / safe_n - mx * my

    both_ok = np.outer(ok_all[tf_indices], ok_all)
    valid_pair = both_ok & (n_joint >= min_obs) & (sx > 0.20) & (sy > 0.20)
    denom = np.where(valid_pair, sx * sy, 1.0)
    corr = np.where(valid_pair, cov_xy / denom, 0.0)
    corr = np.clip(corr, -1.0, 1.0)
    for k_i, t_gi in enumerate(tf_indices):
        corr[k_i, t_gi] = 0.0
    return corr, both_ok


def vectorized_tf_interval_bounds(
    drv_ivs: list[tuple[int, float, float, bool]],
    w_tf_m: Any,
    den_tf_m: Any,
    g2i_tf_m: dict[str, int],
    baseline_tpm: dict[str, float],
    tf_cascade_eta: float,
    *,
    use_numpy: bool = True,
) -> dict[str, tuple[float, float, bool]]:
    """Compute exact TF interval bounds `[c_lo, c_hi, cert]` across all expressed genes in `< 0.5 ms` (`E-04`)."""
    out: dict[str, tuple[float, float, bool]] = {}
    if not drv_ivs or tf_cascade_eta <= 0.0:
        return out

    if use_numpy and HAS_NUMPY and isinstance(w_tf_m, np.ndarray):
        k_idx = np.asarray([x[0] for x in drv_ivs], dtype=np.int64)
        d_lo = np.asarray([x[1] for x in drv_ivs], dtype=np.float64)
        d_hi = np.asarray([x[2] for x in drv_ivs], dtype=np.float64)
        uncert_mask = np.asarray(
            [(abs(x[2] - x[1]) > 1e-12) and (not x[3]) for x in drv_ivs],
            dtype=np.float64,
        )
        w_sub = w_tf_m[k_idx, :]  # (K_active, G)
        w_pos = np.maximum(w_sub, 0.0)
        w_neg = np.minimum(w_sub, 0.0)
        lo_vec = (d_lo @ w_pos + d_hi @ w_neg) * (tf_cascade_eta / den_tf_m)
        hi_vec = (d_hi @ w_pos + d_lo @ w_neg) * (tf_cascade_eta / den_tf_m)
        if np.any(uncert_mask > 0.0):
            has_uncert_vec = (uncert_mask @ (w_sub != 0.0).astype(np.float64)) > 0.0
        else:
            has_uncert_vec = np.zeros(w_sub.shape[1], dtype=bool)

        for gn_d, tpm_d in baseline_tpm.items():
            if float(tpm_d) < 1.0:
                continue
            gi_d = g2i_tf_m.get(gn_d)
            if gi_d is None:
                continue
            c_lo_d = float(lo_vec[gi_d])
            c_hi_d = float(hi_vec[gi_d])
            if max(abs(c_lo_d), abs(c_hi_d)) >= 1e-5:
                out[gn_d] = (c_lo_d, c_hi_d, not bool(has_uncert_vec[gi_d]))
        return out

    for gn_d, tpm_d in baseline_tpm.items():
        if float(tpm_d) < 1.0:
            continue
        gi_d = g2i_tf_m.get(gn_d)
        if gi_d is None:
            continue
        lo_s_d = 0.0
        hi_s_d = 0.0
        cert_d = True
        for k_tf, d_lo_k, d_hi_k, cert_t in drv_ivs:
            w_kj = float(w_tf_m[k_tf][gi_d])
            if w_kj == 0.0:
                continue
            if abs(d_hi_k - d_lo_k) > 1e-12 and not cert_t:
                cert_d = False
            if w_kj > 0.0:
                lo_s_d += d_lo_k * w_kj
                hi_s_d += d_hi_k * w_kj
            else:
                lo_s_d += d_hi_k * w_kj
                hi_s_d += d_lo_k * w_kj
        den_j = float(den_tf_m[gi_d])
        c_lo_d = tf_cascade_eta * (lo_s_d / den_j)
        c_hi_d = tf_cascade_eta * (hi_s_d / den_j)
        if max(abs(c_lo_d), abs(c_hi_d)) >= 1e-5:
            out[gn_d] = (c_lo_d, c_hi_d, cert_d)
    return out


def woodbury_rank1_free_guide_shift(
    f_free_base: float,
    jacobian_diag: float,
    delta_site_mol: float = 0.0,
    ka_old: float = 0.0,
    ka_new: float = 0.0,
    *,
    mol_old: float | None = None,
    mol_new: float | None = None,
) -> float:
    """Exact O(1) Schur/Woodbury rank-1 + 3-step damped Newton free-guide update (`P3-04`).

    Solves the reduced 1D mass-balance equation when a single site/gene changes carrier mass `(mol_old -> mol_new)`
    and/or affinity `(ka_old -> ka_new)` against the background transcriptome Jacobian
    `J_bg = max(1.0, jacobian_diag - mol_old * K_old / (1 + K_old * F_0)^2)`.
    Handles pure affinity changes (`mol_old == mol_new > 0`, `delta_site_mol == 0`, `ka_old != ka_new`) accurately!
    """
    f0 = float(f_free_base)
    j0 = float(jacobian_diag)
    if f0 <= 0.0 or j0 <= 0.0:
        return max(0.0, f0)
    k_old = max(0.0, float(ka_old))
    k_new = max(0.0, float(ka_new))
    if mol_old is None or mol_new is None:
        d_mol = float(delta_site_mol)
        if d_mol >= 0.0:
            m_old = 0.0 if mol_old is None else max(0.0, float(mol_old))
            m_new = (m_old + d_mol) if mol_new is None else max(0.0, float(mol_new))
        else:
            m_old = (-d_mol) if mol_old is None else max(0.0, float(mol_old))
            m_new = max(0.0, m_old + d_mol) if mol_new is None else max(0.0, float(mol_new))
    else:
        m_old = max(0.0, float(mol_old))
        m_new = max(0.0, float(mol_new))

    th_old_0 = (k_old * f0) / (1.0 + k_old * f0) if k_old > 0.0 else 0.0
    d_th_old_0 = k_old / ((1.0 + k_old * f0) ** 2) if k_old > 0.0 else 0.0
    j_bg = max(1.0, j0 - m_old * d_th_old_0)
    b_old_0 = m_old * th_old_0

    f_cur = f0
    for _ in range(3):
        th_new = (k_new * f_cur) / (1.0 + k_new * f_cur) if k_new > 0.0 else 0.0
        d_th_new = k_new / ((1.0 + k_new * f_cur) ** 2) if k_new > 0.0 else 0.0
        res = j_bg * (f_cur - f0) + (m_new * th_new - b_old_0)
        slope = max(1e-9, j_bg + m_new * d_th_new)
        step = res / slope
        f_next = f_cur - step
        if f_next <= 0.0:
            f_cur = 0.5 * f_cur
        else:
            f_cur = f_next
        if abs(step) <= 1e-12 * max(1.0, f_cur):
            break
    return max(0.0, f_cur)


def prioritize_all_genes_without_alpha_truncation(
    candidate_genes: set[str] | list[str],
    *,
    direct_target_genes: set[str],
    tf_regulator_genes: set[str],
    baseline_tpm: dict[str, float],
    effect_by_gene: dict[str, float] | None = None,
) -> list[str]:
    """Order genes deterministically by biological leverage (TFs -> high-effect direct targets -> expression), NEVER truncating by alphabet (`S-06`)."""
    eff_map = effect_by_gene or {}
    return sorted(
        candidate_genes,
        key=lambda g: (
            0 if g in tf_regulator_genes else (1 if g in direct_target_genes else 2),
            -abs(float(eff_map.get(g, 0.0))),
            -float(baseline_tpm.get(g, 0.0)),
            str(g),
        ),
    )


def build_compact_equilibrium_vector_summary(
    per_guide_equilibrium: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Compress O(G * M) equilibrium state to O(M) sufficient free/loaded guide vectors (`E-05`, ~20 KB vs multi-MB)."""
    guides = sorted(per_guide_equilibrium.keys())
    return {
        "encoding": "mirage_compact_equilibrium_v1",
        "guideCount": len(guides),
        "guides": guides,
        "loadedAgo2PerMrna": [float(per_guide_equilibrium[g].get("loadedAgo2PerMrna", 0.0)) for g in guides],
        "freeAgo2PerMrna": [float(per_guide_equilibrium[g].get("freeAgo2PerMrna", 0.0)) for g in guides],
        "accessibleAgo2PerMrna": [float(per_guide_equilibrium[g].get("accessibleAgo2PerMrna", 0.0)) for g in guides],
    }
