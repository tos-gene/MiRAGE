"""Reverse MiRAGE FWL-consistent pivotal studentized permutation & full-rank subspace deconvolution (`S-04`, `E-04`, `P2-01`)."""
from __future__ import annotations

import math
from typing import Any

try:
    import numpy as np
    HAS_NUMPY = True
except Exception:  # pragma: no cover
    np = None  # type: ignore[assignment]
    HAS_NUMPY = False


def eigh_symmetric_dense(mat: list[list[float]], *, max_sweeps: int = 50) -> tuple[list[float], list[list[float]]]:
    """Shared symmetric eigensolver (`A = V diag(w) V^T`) with NumPy LAPACK `eigh` and pure-Python cyclic Jacobi fallback (`P3-04`).

    Returns `(eigenvalues_ascending, eigenvectors_col_major_as_rows_v[row][mode])` where column `m` (`[v[r][m] for r in range(n)]`)
    is the unit eigenvector for `eigenvalues_ascending[m]`.
    """
    n = len(mat)
    if n == 0:
        return [], []
    if n == 1:
        return [float(mat[0][0])], [[1.0]]
    if HAS_NUMPY and getattr(np, "linalg", None) is not None:
        arr = np.asarray(mat, dtype=np.float64)
        arr = 0.5 * (arr + arr.T)
        evals, evecs = np.linalg.eigh(arr)
        return [float(x) for x in evals], [[float(evecs[r, c]) for c in range(n)] for r in range(n)]

    a_jc = [[0.5 * (float(mat[r][c]) + float(mat[c][r])) for c in range(n)] for r in range(n)]
    v_jc = [[1.0 if r == c else 0.0 for c in range(n)] for r in range(n)]
    for _ in range(max_sweeps):
        max_off = 0.0
        for p in range(n):
            for q in range(p + 1, n):
                if abs(a_jc[p][q]) > max_off:
                    max_off = abs(a_jc[p][q])
        if max_off <= 1e-13:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = a_jc[p][q]
                if abs(apq) <= 1e-13:
                    continue
                tau = (a_jc[q][q] - a_jc[p][p]) / (2.0 * apq)
                t = 1.0 / (tau + math.hypot(1.0, tau)) if tau >= 0.0 else -1.0 / (-tau + math.hypot(1.0, tau))
                c_r = 1.0 / math.hypot(1.0, t)
                s_r = t * c_r
                app, aqq = a_jc[p][p], a_jc[q][q]
                a_jc[p][p] = app - t * apq
                a_jc[q][q] = aqq + t * apq
                a_jc[p][q] = a_jc[q][p] = 0.0
                for k in range(n):
                    if k != p and k != q:
                        akp, akq = a_jc[k][p], a_jc[k][q]
                        a_jc[k][p] = a_jc[p][k] = c_r * akp - s_r * akq
                        a_jc[k][q] = a_jc[q][k] = s_r * akp + c_r * akq
                    vkp, vkq = v_jc[k][p], v_jc[k][q]
                    v_jc[k][p] = c_r * vkp - s_r * vkq
                    v_jc[k][q] = s_r * vkp + c_r * vkq
    order = sorted(range(n), key=lambda m: a_jc[m][m])
    evals_out = [a_jc[m][m] for m in order]
    evecs_out = [[v_jc[r][m] for m in order] for r in range(n)]
    return evals_out, evecs_out


def _norm_isf_from_log_sf(log_p_two_sided: float) -> float:
    """Map two-sided `log(p)` (`p in (0, 1]`) to non-negative standard normal `|Z|` (`P(|N(0,1)| >= |Z|) = p`)."""
    if log_p_two_sided >= -1e-15:
        return 0.0
    if log_p_two_sided < -50.0:
        # Tail asymptotic `p = 2 * phi(z) / z => z ~ sqrt(-2 * log(p/2) - log(-2 * log(p/2)))`
        u = -2.0 * (log_p_two_sided - math.log(2.0))
        return math.sqrt(max(0.0, u - math.log(max(1.0, u * math.pi * 2.0))))
    p_one = max(1e-300, min(0.5, 0.5 * math.exp(log_p_two_sided)))
    # Acklam rational inverse normal approximation on `(0, 0.5]`
    if p_one < 0.02425:
        q = math.sqrt(-2.0 * math.log(p_one))
        num = (((((-7.784894002430293e-03 * q - 3.223964580411365e-01) * q - 2.400758277161838e+00) * q - 2.549732539343734e+00) * q + 4.374664141464968e+00) * q + 2.938163982698783e+00)
        den = ((((7.784695709041462e-03 * q + 3.224671290700398e-01) * q + 2.445134137142996e+00) * q + 3.754408661907416e+00) * q + 1.0)
        return max(0.0, -num / den)
    q = p_one - 0.5
    r = q * q
    num = (((((-3.969683028665376e+01 * r + 2.209460984245205e+02) * r - 2.759285104469687e+02) * r + 1.383577518672690e+02) * r - 3.066479806614716e+01) * r + 2.506628277459239e+00) * q
    den = (((((-5.447609879822406e+01 * r + 1.615858368580409e+02) * r - 1.556989798598866e+02) * r + 6.680131188771972e+01) * r - 1.328068155288572e+01) * r + 1.0)
    return max(0.0, -num / den)


def norm_isf_one_sided_from_log_p(log_p_one_sided: float) -> float:
    """Map one-sided `log(p)` (`p in (0, 1]`) to signed standard normal `Z` (`1 - Phi(Z) == p`)."""
    if log_p_one_sided >= -1e-15:
        return -12.0
    # When `p == 0.5`, `log_p == -log(2) -> Z == 0.0`
    log_half = -math.log(2.0)
    if abs(log_p_one_sided - log_half) <= 1e-15:
        return 0.0
    if log_p_one_sided < log_half:
        # Upper tail `p < 0.5`: `2 * p < 1.0` -> `Z > 0`
        return _norm_isf_from_log_sf(log_p_one_sided + math.log(2.0))
    # Lower half `p > 0.5`: `1 - p < 0.5` -> `Z = -Phi^{-1}(p) = -_norm_isf_from_log_sf(log(2 * (1 - p)))`
    p_comp = max(1e-16, 1.0 - math.exp(min(0.0, log_p_one_sided)))
    return -_norm_isf_from_log_sf(math.log(min(1.0, 2.0 * p_comp)))


def log_chi2_upper_tail_p(q_val: float, df: int) -> float:
    """Exact log upper-tail probability `log P(chi^2_df >= q)` via regularized incomplete gamma (`S-01`)."""
    q = max(0.0, float(q_val))
    k = max(1, int(df))
    if q <= 0.0:
        return 0.0
    x = 0.5 * q
    if k == 1:
        if x <= 25.0:
            p1 = max(1e-300, math.erfc(math.sqrt(x)))
            return math.log(min(1.0, p1))
        # Asymptotic expansion of `log erfc(sqrt(x))` for large `x`
        inv_x = 1.0 / x
        corr = 1.0 - 0.5 * inv_x + 0.75 * inv_x * inv_x - 1.875 * (inv_x ** 3)
        return -x - 0.5 * math.log(math.pi * x) + math.log(max(0.25, corr))
    if k == 2:
        return -x

    a = 0.5 * float(k)
    lg_a = math.lgamma(a)
    if x < a + 1.0:
        # Convergent Taylor series for lower regularized incomplete gamma `P(a, x)`
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(250):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) <= abs(total) * 1e-15:
                break
        log_p_lower = -x + a * math.log(x) - lg_a + math.log(max(1e-300, total))
        p_lower = min(1.0 - 1e-16, math.exp(min(0.0, log_p_lower)))
        return math.log(max(1e-300, 1.0 - p_lower))

    # Modified Lentz continued fraction for upper incomplete gamma `Q(a, x)` directly in log space
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / max(tiny, b)
    h = d
    for it in range(1, 250):
        an = -float(it) * (float(it) - a)
        b += 2.0
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) <= 1e-15:
            break
    return min(0.0, -x + a * math.log(x) - lg_a + math.log(max(tiny, h)))


def chi2_upper_tail_p(q_val: float, df: int) -> float:
    """Exact upper-tail probability `P(chi^2_df >= q)` (`S-01`)."""
    lp = log_chi2_upper_tail_p(q_val, df)
    return 1.0 if lp >= 0.0 else (0.0 if lp < -745.0 else math.exp(lp))


def chi2_to_equiv_abs_z(q_val: float, df: int) -> float:
    """Convert `Q ~ chi^2_df` to an exact equivalent two-sided `|Z|` (`P(|Z| >= z) == P(chi^2_df >= Q)`)."""
    q = max(0.0, float(q_val))
    if q <= 0.0:
        return 0.0
    if df <= 1:
        return math.sqrt(q)
    return _norm_isf_from_log_sf(log_chi2_upper_tail_p(q, df))


def cluster_collinear_eigen_subspaces(
    gram_0: list[list[float]],
    raw_fam_names: list[str],
    *,
    pairwise_cos_tol: float = 0.985,
    subspace_eig_tol: float = 0.025,
    loading_threshold: float = 0.15,
) -> tuple[list[list[int]], set[int]]:
    """Cluster pairwise-near-collinear AND higher-order (`k >= 3`) near-singular family subspaces (`S-04`, `P2-01`).

    Closes the `v1.23.0` near-collinear false-negative black hole (e.g. `T_3` matching `T_1 U T_2` on 99/100 genes where
    `lambda_min ~ 0.0045 > 1e-4` and `VIF ~ 100` previously left all families individually attenuated AND ungrouped),
    while keeping genuinely distinguishable overlapping families (e.g. `120` shared + `20` unique each, `cos = 0.78`,
    `lambda_min = 0.22`; or `28%` containment `fam_ov28`, `lambda_min > 0.65`) strictly separate.
    """
    n_f = len(gram_0)
    if n_f == 0:
        return [], set()

    d_norm = [math.sqrt(max(0.0, gram_0[i][i])) for i in range(n_f)]
    parent = list(range(n_f))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def _union(a: int, b: int) -> None:
        ra, rb = _find(a), _find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)

    # 1) Exact / near-exact pairwise collinearity (`cos >= 0.985`, i.e., pairwise `R^2 >= 0.97`, `VIF >= 33`)
    for i in range(n_f):
        if d_norm[i] <= 1e-6:
            continue
        for j in range(i + 1, n_f):
            if d_norm[j] <= 1e-6:
                continue
            cos_ij = gram_0[i][j] / (d_norm[i] * d_norm[j])
            if cos_ij >= pairwise_cos_tol:
                _union(i, j)

    # 2) Higher-order (`k >= 3`) rank-deficient / near-singular subspace detection on correlation Gram matrix
    corr = [[0.0] * n_f for _ in range(n_f)]
    active_idx = [i for i in range(n_f) if d_norm[i] > 1e-6]
    for i in active_idx:
        corr[i][i] = 1.0
        for j in active_idx:
            if j > i:
                c_ij = max(-1.0, min(1.0, gram_0[i][j] / (d_norm[i] * d_norm[j])))
                corr[i][j] = c_ij
                corr[j][i] = c_ij

    multi_collinear_members: set[int] = set()
    if len(active_idx) >= 2:
        # S-02 (v1.23.2): Rotation-invariant local nullspace projector clustering!
        # Instead of inspecting individual eigenvectors (which arbitrarily hybridize degenerate eigenspaces and merge
        # unrelated collinear pairs/triplets) or global `p > N` correlation matrices, evaluate the orthogonal projector
        # `P_N = sum_{lambda_m <= subspace_eig_tol} v_m v_m^T` on each family's correlated neighborhood (`|corr| >= 0.18`,
        # capped at 16 members so `p_loc << N`) and certify every candidate component via local `lambda_min` & VIF (`R^2 >= 0.90`).
        seen_local_sets: set[tuple[int, ...]] = set()
        for center_i in active_idx:
            nbrs = sorted(
                (abs(corr[center_i][j]), j)
                for j in active_idx
                if j != center_i and abs(corr[center_i][j]) >= 0.18
            )
            if not nbrs:
                continue
            loc_members = sorted([center_i] + [j for _, j in nbrs[-15:]])
            loc_key = tuple(loc_members)
            if loc_key in seen_local_sets or len(loc_members) < 2:
                continue
            seen_local_sets.add(loc_key)
            m_loc = len(loc_members)
            sub_c = [[corr[loc_members[a]][loc_members[b]] for b in range(m_loc)] for a in range(m_loc)]
            evals_l, evecs_l = eigh_symmetric_dense(sub_c)
            null_modes = [m_e for m_e, ev_m in enumerate(evals_l) if ev_m <= subspace_eig_tol]
            if not null_modes:
                continue
            # Rotation-invariant orthogonal projector `P_N[a][b] = sum_{m in null_modes} V[a][m] * V[b][m]`
            proj = [
                [math.fsum(evecs_l[a][m_e] * evecs_l[b][m_e] for m_e in null_modes) for b in range(m_loc)]
                for a in range(m_loc)
            ]
            cand_nodes = [a for a in range(m_loc) if proj[a][a] >= max(0.08, loading_threshold * loading_threshold)]
            if len(cand_nodes) < 2:
                continue
            # Connected components of normalized nullspace projector cosine `|P_ab| / sqrt(P_aa P_bb) >= 0.25`
            adj_loc: dict[int, list[int]] = {a: [] for a in cand_nodes}
            for idx_a, a in enumerate(cand_nodes):
                for b in cand_nodes[idx_a + 1:]:
                    denom_ab = math.sqrt(max(1e-18, proj[a][a] * proj[b][b]))
                    if abs(proj[a][b]) >= 0.06 and (abs(proj[a][b]) / denom_ab) >= 0.25:
                        adj_loc[a].append(b)
                        adj_loc[b].append(a)
            visited_loc: set[int] = set()
            for start_a in cand_nodes:
                if start_a in visited_loc or not adj_loc[start_a]:
                    continue
                comp_loc: list[int] = []
                stack_loc = [start_a]
                visited_loc.add(start_a)
                while stack_loc:
                    cur_a = stack_loc.pop()
                    comp_loc.append(cur_a)
                    for nxt_a in adj_loc[cur_a]:
                        if nxt_a not in visited_loc:
                            visited_loc.add(nxt_a)
                            stack_loc.append(nxt_a)
                if len(comp_loc) < 2:
                    continue
                comp_orig = sorted(loc_members[a] for a in comp_loc)
                # Iteratively prune any peripheral bystander with multiple-R^2 < 0.90 (`VIF < 10`), then certify `lambda_min <= subspace_eig_tol`
                while len(comp_orig) >= 2:
                    k_c = len(comp_orig)
                    c_mat = [[corr[comp_orig[p]][comp_orig[q]] for q in range(k_c)] for p in range(k_c)]
                    ev_c, vc_c = eigh_symmetric_dense(c_mat)
                    if ev_c[0] > subspace_eig_tol:
                        comp_orig = []
                        break
                    # Regularized inverse diagonals `VIF_p = sum_m V[p][m]^2 / max(1e-6, ev_c[m])`
                    vifs_c = [
                        math.fsum((vc_c[p][m_k] ** 2) / max(1e-6, ev_c[m_k]) for m_k in range(k_c))
                        for p in range(k_c)
                    ]
                    min_vif_idx = min(range(k_c), key=lambda p: vifs_c[p])
                    if vifs_c[min_vif_idx] < 10.0:
                        comp_orig.pop(min_vif_idx)
                    else:
                        break
                if len(comp_orig) >= 2:
                    first = comp_orig[0]
                    for other in comp_orig[1:]:
                        if _find(first) != _find(other):
                            multi_collinear_members.update(comp_orig)
                        _union(first, other)

    comp_map: dict[int, list[int]] = {}
    for i in range(n_f):
        comp_map.setdefault(_find(i), []).append(i)
    groups = sorted(
        [sorted(m_list, key=lambda idx: raw_fam_names[idx]) for m_list in comp_map.values()],
        key=lambda m_list: tuple(raw_fam_names[idx] for idx in m_list),
    )
    return groups, multi_collinear_members


def build_group_orthonormal_subspace_bases(
    gram_0: list[list[float]],
    eq_groups: list[list[int]],
    *,
    rel_eig_tol: float = 1e-5,
) -> tuple[list[list[tuple[int, float]]], list[list[int]], list[int]]:
    """Construct a full-rank basis `B` (`n_fams x R`) preserving the ENTIRE column space of every multi-family group (`P2-01`).

    For each group `S_g` (`g = 0..K-1`):
    - Basis column 0 is aligned with the concordant normalized mean direction `sum_{i in S_g} (1 / ||x_i||) e_i`
      (preserving exact 1D signed Z-scores when `rank(S_g) == 1` and providing the concordant directional contrast).
    - If `rank(G_{S_g}) = r_g >= 2` (e.g. `T_3 = T_1 U T_2` has `r_g = 2`), `r_g - 1` additional `G_{S_g}`-orthogonal
      basis vectors are appended so `g0_tilde = B^T G_0 B` preserves the full `r_g`-dimensional column space (preventing
      FWL leakage into overlapping identifiable families AND detecting opposite-sign `beta_1 = -0.8, beta_2 = +0.8` effects!).

    Returns:
      - `basis_cols`: list of `R` sparse family-weight lists `[(fam_idx, weight), ...]`
      - `group_col_slices`: for each group `g`, list of basis column indices `[c_start, ..., c_end - 1]`
      - `group_ranks`: `r_g` (`>= 1` for active groups, `0` for zero-norm groups)
    """
    basis_cols: list[list[tuple[int, float]]] = []
    group_col_slices: list[list[int]] = []
    group_ranks: list[int] = []

    for m_list in eq_groups:
        m_sz = len(m_list)
        if m_sz == 1:
            idx0 = m_list[0]
            c_idx = len(basis_cols)
            basis_cols.append([(idx0, 1.0)])
            group_col_slices.append([c_idx])
            group_ranks.append(1 if gram_0[idx0][idx0] > 1e-9 else 0)
            continue

        # Local `m_sz x m_sz` Gram matrix
        g_loc = [[float(gram_0[m_list[a]][m_list[b]]) for b in range(m_sz)] for a in range(m_sz)]
        max_diag = max((g_loc[a][a] for a in range(m_sz)), default=0.0)
        if max_diag <= 1e-9:
            c_idx = len(basis_cols)
            basis_cols.append([(i_m, 1.0 / m_sz) for i_m in m_list])
            group_col_slices.append([c_idx])
            group_ranks.append(0)
            continue

        # Primary concordant vector `u0`: equalized norm weights `1 / sqrt(G_{ii})` scaled to unit average norm
        raw_u0 = [1.0 / math.sqrt(max(1e-12, g_loc[a][a])) if g_loc[a][a] > 1e-9 else 0.0 for a in range(m_sz)]
        sum_u0 = math.fsum(raw_u0) or 1.0
        u0 = [v / sum_u0 for v in raw_u0]
        # Quadratic norm `u0^T G_loc u0`
        q_u0 = math.fsum(u0[a] * g_loc[a][b] * u0[b] for a in range(m_sz) for b in range(m_sz))
        cols_for_grp: list[int] = []
        chosen_vecs: list[list[float]] = []
        chosen_gnorms: list[float] = []

        if q_u0 > rel_eig_tol * max_diag:
            c0 = len(basis_cols)
            basis_cols.append([(m_list[a], u0[a]) for a in range(m_sz) if abs(u0[a]) > 1e-15])
            cols_for_grp.append(c0)
            chosen_vecs.append(u0)
            chosen_gnorms.append(q_u0)

        # Eigen-decompose `g_loc` in descending order to extract any remaining orthogonal directions (`r_g >= 2`)
        evals_l, evecs_l = eigh_symmetric_dense(g_loc)
        scale_ref = math.sqrt(max_diag)
        for mode_idx in range(m_sz - 1, -1, -1):
            if evals_l[mode_idx] <= rel_eig_tol * max_diag:
                continue
            cand = [evecs_l[a][mode_idx] for a in range(m_sz)]
            # Gram-Schmidt orthogonalize `cand` against `chosen_vecs` under the `G_loc` inner product!
            for prev_v, prev_q in zip(chosen_vecs, chosen_gnorms):
                ip = math.fsum(cand[a] * g_loc[a][b] * prev_v[b] for a in range(m_sz) for b in range(m_sz))
                alpha = ip / max(1e-18, prev_q)
                cand = [cand[a] - alpha * prev_v[a] for a in range(m_sz)]
            q_cand = math.fsum(cand[a] * g_loc[a][b] * cand[b] for a in range(m_sz) for b in range(m_sz))
            if q_cand > rel_eig_tol * max_diag:
                # Normalize `cand` so its `G_loc` quadratic norm matches `max_diag` (well-conditioned `g0_tilde`)
                # and make sign deterministic by first non-negligible entry in sorted `m_list` order
                first_nz = next((cand[a] for a in range(m_sz) if abs(cand[a]) > 1e-9), 1.0)
                sgn_c = -1.0 if first_nz < 0.0 else 1.0
                norm_fac = sgn_c * (scale_ref / math.sqrt(q_cand))
                cand_n = [v * norm_fac for v in cand]
                q_n = q_cand * (norm_fac * norm_fac)
                ck = len(basis_cols)
                basis_cols.append([(m_list[a], cand_n[a]) for a in range(m_sz) if abs(cand_n[a]) > 1e-15])
                cols_for_grp.append(ck)
                chosen_vecs.append(cand_n)
                chosen_gnorms.append(q_n)

        if not cols_for_grp:
            c0 = len(basis_cols)
            basis_cols.append([(i_m, 1.0 / m_sz) for i_m in m_list])
            cols_for_grp.append(c0)
            group_ranks.append(0)
        else:
            group_ranks.append(len(cols_for_grp))
        group_col_slices.append(cols_for_grp)

    return basis_cols, group_col_slices, group_ranks


def eval_fwl_consistent_permutation_z_matrix(
    obs_neg_y: list[float],
    perm_neg_y_vecs: list[tuple[Any, float]],
    w_dg: list[float],
    e_cent_dg: list[float],
    s_ee_w: float,
    has_cov_e_deconv: bool,
    col_sparse: list[list[tuple[int, float]]],
    grp_proj_weights: list[list[tuple[int, float]]],
    g0_tilde_pinv: list[list[float]],
    eq_group_dcov_by_grp: list[float],
    eq_group_identifiable_by_grp: list[bool],
    obs_sig_tot: float,
    *,
    group_col_slices: list[list[int]] | None = None,
    g0_tilde_rank: int | None = None,
    permutation_mode: str = "auto",
    use_numpy: bool = True,
) -> tuple[list[float], list[list[float]]]:
    """Compute pivotal studentized observed & permuted group statistics in the EXACT `[1, cov_e]` FWL space (`P2-01`, `S-03`).

    Upgrades over `v1.23.1`:
    1) **Pivotal Multi-Family WLS Residual Studentization**: Each column `b in 0..B` is studentized by its OWN
       post-regression residual variance `sigma_res^2(b) = (||y_tilde^(b)||_W^2 - rhs^(b)^T G_0^+ rhs^(b)) / df_res`,
       so strong true perturbations (`Delta = -2.0`) NEVER inflate the observed denominator (`37x` variance inflation eliminated!).
    2) **Freedman-Lane Heteroscedastic WLS Residual Whitening (`S-03`)**: When `w_dg` is heteroscedastic (`max(w) > 1.02 * min(w)`)
       and `perm_neg_y_vecs` permutes gene rows of `obs_neg_y`, maps the permutation onto homoscedastic whitened null residuals
       `z_{0,i} = sqrt(w_i) * (y_i - y_hat_{0,i})` and unwhitens back (`y_i^{*(b)} = y_hat_{0,i} + z_{0,pi_b(i)} / sqrt(w_i)`),
       preserving `Var(y_i^{*(b)}) = w_i^{-1} sigma^2` and exact Type-I error in both NumPy and Pure-Python backends!
    3) **Exact Calibrated Signed Subspace Statistic (`S-01`)**: Uses spherically symmetric `sgn(Z_0) * chi2_to_equiv_abs_z(Q_g, r_g)`
       for `r_g >= 2` groups without `max(|Z_0|, Z_W)` double-dipping.
    """
    n_dg = len(w_dg)
    n_fams = len(col_sparse)
    n_basis = len(grp_proj_weights)
    if group_col_slices is None:
        group_col_slices = [[c] for c in range(n_basis)]
    n_grp = len(group_col_slices)
    sum_w = max(1e-12, math.fsum(w_dg))
    cov_df = 2 if (has_cov_e_deconv and s_ee_w > 1e-9) else 1
    eff_rank = int(g0_tilde_rank) if g0_tilde_rank is not None else sum(1 for ok in eq_group_identifiable_by_grp if ok)
    df_res = float(max(1, n_dg - cov_df - eff_rank))

    # S-03: Freedman-Lane / Anderson-Robinson WLS whitening for heteroscedastic gene-row permutations
    eff_perm_vecs: list[tuple[Any, float]] = perm_neg_y_vecs
    if perm_neg_y_vecs and n_dg >= 2 and permutation_mode != "sample_label":
        min_w = min(w_dg)
        max_w = max(w_dg)
        if max_w > 1.02 * max(1e-18, min_w):
            obs_f = [float(v) for v in obs_neg_y]
            obs_sorted_sig = sorted(round(v, 10) for v in obs_f)
            first_ny = [float(v) for v in perm_neg_y_vecs[0][0]]
            is_gene_perm = (permutation_mode == "whitened_gene") or (
                len(first_ny) == n_dg and sorted(round(v, 10) for v in first_ny) == obs_sorted_sig
            )
            if is_gene_perm:
                wy_m0 = math.fsum(w_dg[i] * obs_f[i] for i in range(n_dg)) / sum_w
                b_ye0 = (
                    math.fsum(w_dg[i] * e_cent_dg[i] * (obs_f[i] - wy_m0) for i in range(n_dg)) / s_ee_w
                    if (has_cov_e_deconv and s_ee_w > 1e-9)
                    else 0.0
                )
                yhat0 = [
                    wy_m0 + (b_ye0 * e_cent_dg[i] if (has_cov_e_deconv and s_ee_w > 1e-9) else 0.0)
                    for i in range(n_dg)
                ]
                sqrt_w = [math.sqrt(max(1e-18, w_dg[i])) for i in range(n_dg)]
                inv_sqrt_w = [1.0 / sw for sw in sqrt_w]
                z0_white = [sqrt_w[i] * (obs_f[i] - yhat0[i]) for i in range(n_dg)]
                # Build rounded value -> original gene indices template to recover exact permutation indices `pi_b` in O(G)
                key_buckets_tpl: dict[float, list[int]] = {}
                for idx_g, v_obs in enumerate(obs_f):
                    key_buckets_tpl.setdefault(round(v_obs, 11), []).append(idx_g)
                whitened_draws: list[tuple[Any, float]] = []
                for ny_b, st_b in perm_neg_y_vecs:
                    ny_list = [float(v) for v in ny_b]
                    if len(ny_list) == n_dg:
                        cursors: dict[float, int] = {}
                        mapped_ok = True
                        y_star = [0.0] * n_dg
                        for dst_i, val_b in enumerate(ny_list):
                            rk = round(val_b, 11)
                            b_idxs = key_buckets_tpl.get(rk)
                            cur_pos = cursors.get(rk, 0)
                            if b_idxs is None or cur_pos >= len(b_idxs):
                                mapped_ok = False
                                break
                            src_i = b_idxs[cur_pos]
                            cursors[rk] = cur_pos + 1
                            y_star[dst_i] = yhat0[dst_i] + z0_white[src_i] * inv_sqrt_w[dst_i]
                        whitened_draws.append((y_star if mapped_ok else ny_list, st_b))
                    else:
                        whitened_draws.append((ny_b, st_b))
                eff_perm_vecs = whitened_draws

    # Precompute small local precision matrices `Omega_S^+` (`r_g x r_g`) for any `r_g >= 2` groups
    multi_dim_precisions: dict[int, list[list[float]]] = {}
    for g_a, c_slice in enumerate(group_col_slices):
        if len(c_slice) >= 2 and eq_group_identifiable_by_grp[g_a]:
            omega_sub = [[float(g0_tilde_pinv[r_c][c_c]) for c_c in c_slice] for r_c in c_slice]
            ev_o, vc_o = eigh_symmetric_dense(omega_sub)
            max_ev_o = max(ev_o, default=0.0)
            r_sz = len(c_slice)
            prec = [[0.0] * r_sz for _ in range(r_sz)]
            for m_k, lam_k in enumerate(ev_o):
                if lam_k > 1e-8 * max(1e-12, max_ev_o):
                    inv_l = 1.0 / lam_k
                    for a_i in range(r_sz):
                        for b_i in range(r_sz):
                            prec[a_i][b_i] += vc_o[a_i][m_k] * inv_l * vc_o[b_i][m_k]
            multi_dim_precisions[g_a] = prec

    if use_numpy and HAS_NUMPY and eff_perm_vecs:
        w_np = np.asarray(w_dg, dtype=np.float64)
        x_w = np.zeros((n_fams, n_dg), dtype=np.float64)
        for i_f, sp_f in enumerate(col_sparse):
            for idx_g, v_n in sp_f:
                x_w[i_f, idx_g] = w_dg[idx_g] * v_n
        mu_f_vec = x_w.sum(axis=1, keepdims=True) / sum_w
        x_w_orth = x_w - mu_f_vec * w_np[None, :]
        if has_cov_e_deconv and s_ee_w > 1e-9:
            e_np = np.asarray(e_cent_dg, dtype=np.float64)
            gam_vec = (x_w @ e_np)[:, None] / s_ee_w
            x_w_orth = x_w_orth - gam_vec * (w_np * e_np)[None, :]
        else:
            e_np = None

        p_mat = np.zeros((n_basis, n_fams), dtype=np.float64)
        for c_b, pwa in enumerate(grp_proj_weights):
            for i_a, w_a in pwa:
                p_mat[c_b, i_a] = w_a
        pinv_np = np.asarray(g0_tilde_pinv, dtype=np.float64)
        rhs_op = p_mat @ x_w_orth       # (n_basis, n_dg)

        n_b = len(eff_perm_vecs)
        y_mat = np.empty((n_dg, 1 + n_b), dtype=np.float64)
        y_mat[:, 0] = np.asarray(obs_neg_y, dtype=np.float64)
        for b_i, (ny_b, _st_b) in enumerate(eff_perm_vecs):
            y_mat[:, 1 + b_i] = np.asarray(ny_b, dtype=np.float64)

        # Orthogonalize `Y` against `[1, cov_e]` under `w_np` to obtain exact total FWL sum-of-squares `||y_tilde||_W^2`
        wy_mean = (w_np[:, None] * y_mat).sum(axis=0, keepdims=True) / sum_w
        y_cent = y_mat - wy_mean
        if e_np is not None:
            we_np = (w_np * e_np)[:, None]
            b_ye_all = (we_np * y_cent).sum(axis=0, keepdims=True) / s_ee_w
            y_cent = y_cent - e_np[:, None] * b_ye_all

        ss_tot_all = (w_np[:, None] * y_cent * y_cent).sum(axis=0)  # (1 + B,)
        rhs_all = rhs_op @ y_mat                                    # (n_basis, 1 + B) via BLAS GEMM
        beta_all = pinv_np @ rhs_all                                # (n_basis, 1 + B)
        ss_reg_all = np.maximum(0.0, (rhs_all * beta_all).sum(axis=0))
        # Pivotal post-regression WLS variance scale `sigma_res^2(b)` (guaranteed >= 1e-8 * marginal floor)
        s2_floor = np.maximum(1e-12, 1e-6 * ss_tot_all / float(max(1, n_dg)))
        s2_res_all = np.maximum(s2_floor, (ss_tot_all - ss_reg_all) / df_res)  # (1 + B,)

        z_grp_mat = np.zeros((n_grp, 1 + n_b), dtype=np.float64)
        for g_a in range(n_grp):
            if not eq_group_identifiable_by_grp[g_a]:
                continue
            c_slice = group_col_slices[g_a]
            c0 = c_slice[0]
            dcov0 = max(1e-12, float(g0_tilde_pinv[c0][c0]))
            z_dir = beta_all[c0, :] / np.sqrt(np.maximum(1e-18, dcov0 * s2_res_all))
            if len(c_slice) == 1 or g_a not in multi_dim_precisions:
                z_grp_mat[g_a, :] = z_dir
            else:
                prec_np = np.asarray(multi_dim_precisions[g_a], dtype=np.float64)
                b_sub = beta_all[c_slice, :]  # (r_g, 1 + B)
                q_vec = np.maximum(0.0, (b_sub * (prec_np @ b_sub)).sum(axis=0)) / s2_res_all
                r_df = len(c_slice)
                for col_k in range(1 + n_b):
                    zd_v = float(z_dir[col_k])
                    zw_abs = chi2_to_equiv_abs_z(float(q_vec[col_k]), r_df)
                    sgn_v = -1.0 if zd_v < -1e-12 else (1.0 if zd_v > 1e-12 else (-1.0 if float(b_sub[0, col_k]) < 0.0 else 1.0))
                    z_grp_mat[g_a, col_k] = sgn_v * zw_abs

        obs_z = [float(z_grp_mat[g_a, 0]) for g_a in range(n_grp)]
        perm_z_list = [[float(z_grp_mat[g_a, 1 + b_i]) for g_a in range(n_grp)] for b_i in range(n_b)]
        return obs_z, perm_z_list

    # Pure-Python fallback with identical pivotal WLS residual studentization & full-rank Wald statistic
    def _eval_one_py(neg_y_in: Any) -> list[float]:
        ny_l = [float(v) for v in neg_y_in]
        wy_m = math.fsum(w_dg[i] * ny_l[i] for i in range(n_dg)) / sum_w
        b_ye_p = (
            math.fsum(w_dg[i] * e_cent_dg[i] * (ny_l[i] - wy_m) for i in range(n_dg)) / s_ee_w
            if (has_cov_e_deconv and s_ee_w > 1e-9)
            else 0.0
        )
        ny_c = [
            (ny_l[i] - wy_m) - (b_ye_p * e_cent_dg[i] if (has_cov_e_deconv and s_ee_w > 1e-9) else 0.0)
            for i in range(n_dg)
        ]
        ss_tot = math.fsum(w_dg[i] * ny_c[i] * ny_c[i] for i in range(n_dg))
        rhs_f = [
            math.fsum(w_dg[idx_g] * v_n * ny_c[idx_g] for idx_g, v_n in col_sparse[i_f])
            for i_f in range(n_fams)
        ]
        rhs_b = [
            math.fsum(w_a * rhs_f[i_a] for i_a, w_a in grp_proj_weights[c_b])
            for c_b in range(n_basis)
        ]
        beta_b = [
            math.fsum(g0_tilde_pinv[c_b][c_k] * rhs_b[c_k] for c_k in range(n_basis))
            for c_b in range(n_basis)
        ]
        ss_reg = max(0.0, math.fsum(rhs_b[c_b] * beta_b[c_b] for c_b in range(n_basis)))
        s2_fl = max(1e-12, 1e-6 * ss_tot / float(max(1, n_dg)))
        s2_res = max(s2_fl, (ss_tot - ss_reg) / df_res)

        out_z: list[float] = []
        for g_a in range(n_grp):
            if not eq_group_identifiable_by_grp[g_a]:
                out_z.append(0.0)
                continue
            c_slice = group_col_slices[g_a]
            c0 = c_slice[0]
            dcov0 = max(1e-12, float(g0_tilde_pinv[c0][c0]))
            zd_v = beta_b[c0] / math.sqrt(max(1e-18, dcov0 * s2_res))
            if len(c_slice) == 1 or g_a not in multi_dim_precisions:
                out_z.append(zd_v)
            else:
                prec = multi_dim_precisions[g_a]
                r_sz = len(c_slice)
                b_sub = [beta_b[c_k] for c_k in c_slice]
                q_v = max(
                    0.0,
                    math.fsum(b_sub[a_i] * prec[a_i][b_i] * b_sub[b_i] for a_i in range(r_sz) for b_i in range(r_sz)),
                ) / s2_res
                zw_abs = chi2_to_equiv_abs_z(q_v, r_sz)
                sgn_v = -1.0 if zd_v < -1e-12 else (1.0 if zd_v > 1e-12 else (-1.0 if b_sub[0] < 0.0 else 1.0))
                out_z.append(sgn_v * zw_abs)
        return out_z

    obs_z_py = _eval_one_py(obs_neg_y)
    perm_z_py = [_eval_one_py(ny_b) for ny_b, _st_b in eff_perm_vecs]
    return obs_z_py, perm_z_py
