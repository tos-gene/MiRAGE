"""Signed TF->target coregulation inference, CollecTRI/DoRothEA/TRRUST prior blending & cascade propagation (`S5`)."""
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
    '_bound_continuous_tf_drive_box',
    '_compute_continuous_tf_drive',
    'get_tf_coregulation_model',
    'propagate_tf_cascade',
]

def get_tf_coregulation_model(
    db_path: Path,
    *,
    conn: sqlite3.Connection | None = None,
    exclude_lineage_specific_edges: bool = False,
) -> dict[str, Any] | None:
    """Build or fetch cached cross-profile TF -> Target signed co-expression + sidecar regulon matrix (snapshot & sidecar-hash synchronized)."""
    resolved = str(db_path.resolve())
    owns_conn = conn is None
    active_conn = sqlite3.connect(db_path) if owns_conn else conn
    assert active_conn is not None
    base_corr_entry: dict[str, Any] | None = None
    try:
        _bundle_tf, snap_hash = _ec._get_synchronized_db_bundle_and_hash(active_conn)
        n_tf_cat = len(HUMAN_TF_REGULATORS)
        tf_atlas_cur = _ec.get_biophysical_sidecar_atlas()
        atlas_sha_key = f"{tf_atlas_cur.source_sha256 or 'builtin'}:ntf{n_tf_cat}:np{int(_ec.HAS_NUMPY)}"
        cache_key = (resolved, snap_hash, atlas_sha_key, bool(exclude_lineage_specific_edges))
        base_key = (snap_hash, n_tf_cat, bool(_ec.HAS_NUMPY))
        with _ec._TF_MATRIX_LOCK:
            if cache_key in _ec._TF_MATRIX_CACHE:
                return _ec._TF_MATRIX_CACHE[cache_key]
            if base_key in _ec._TF_BASE_CORR_CACHE:
                base_corr_entry = _ec._TF_BASE_CORR_CACHE[base_key]
                if base_corr_entry is None:
                    _ec._TF_MATRIX_CACHE[cache_key] = None
                    return None

        if base_corr_entry is None and _ec.HAS_NUMPY:
            disk_base = _ec._load_or_save_tf_base_npz_cache(snap_hash, n_tf_cat)
            if disk_base is not None:
                base_corr_entry = disk_base
                with _ec._TF_MATRIX_LOCK:
                    _ec._TF_BASE_CORR_CACHE[base_key] = base_corr_entry

        if base_corr_entry is None:
            prof_rows = active_conn.execute(
                "SELECT profile_id, tissue_code, condition FROM expression_profile ORDER BY profile_id"
            ).fetchall()
            if len(prof_rows) < 6:
                with _ec._TF_MATRIX_LOCK:
                    _ec._TF_BASE_CORR_CACHE[base_key] = None
                    _ec._TF_MATRIX_CACHE[cache_key] = None
                return None
            genes_all = sorted(
                {str(r[0]) for r in active_conn.execute("SELECT DISTINCT gene_symbol FROM mrna_expression").fetchall()}
            )
            g2i = {g: idx for idx, g in enumerate(genes_all)}
            tf_indices = [g2i[g] for g in sorted(HUMAN_TF_REGULATORS) if g in g2i]
            if not tf_indices:
                with _ec._TF_MATRIX_LOCK:
                    _ec._TF_BASE_CORR_CACHE[base_key] = None
                    _ec._TF_MATRIX_CACHE[cache_key] = None
                return None
            tf_names = [genes_all[idx] for idx in tf_indices]
            by_tissue: dict[str, dict[str, int]] = {}
            n_g = len(genes_all)
            n_p = len(prof_rows)

            if _ec.HAS_NUMPY:
                mat_all = _ec.np.zeros((n_g, n_p), dtype=_ec.np.float64)
                obs_all = _ec.np.zeros((n_g, n_p), dtype=bool)
                for col, (pid, tcode, cond) in enumerate(prof_rows):
                    by_tissue.setdefault(str(tcode), {})[str(cond)] = col
                    for gene, tpm in active_conn.execute("SELECT gene_symbol, tpm FROM mrna_expression WHERE profile_id = ?", (pid,)):
                        gi_row = g2i[str(gene)]
                        mat_all[gi_row, col] = math.log2(max(0.0, float(tpm)) + 1.0)
                        obs_all[gi_row, col] = True
            else:
                py_mat = [[0.0] * n_p for _ in range(n_g)]
                py_obs = [[False] * n_p for _ in range(n_g)]
                for col, (pid, tcode, cond) in enumerate(prof_rows):
                    by_tissue.setdefault(str(tcode), {})[str(cond)] = col
                    for gene, tpm in active_conn.execute("SELECT gene_symbol, tpm FROM mrna_expression WHERE profile_id = ?", (pid,)):
                        gi_row = g2i[str(gene)]
                        py_mat[gi_row][col] = math.log2(max(0.0, float(tpm)) + 1.0)
                        py_obs[gi_row][col] = True
    finally:
        if owns_conn:
            active_conn.close()

    r_cut = 0.50
    if base_corr_entry is None:
        paired_c = [by_tissue[t]["cancer"] for t in sorted(by_tissue) if "normal" in by_tissue[t] and "cancer" in by_tissue[t]]
        paired_n = [by_tissue[t]["normal"] for t in sorted(by_tissue) if "normal" in by_tissue[t] and "cancer" in by_tissue[t]]
        if _ec.HAS_NUMPY:
            corr_pan, _both_pan_ok = _ec.exact_masked_tf_corr_blas(mat_all, obs_all, tf_indices, 6)
            if len(paired_c) >= 4:
                dmat = mat_all[:, paired_c] - mat_all[:, paired_n]
                dmask = obs_all[:, paired_c] & obs_all[:, paired_n]
                corr_del, both_del_ok = _ec.exact_masked_tf_corr_blas(dmat, dmask, 4) if False else _ec.exact_masked_tf_corr_blas(dmat, dmask, tf_indices, 4)
                joint_del_cnt = dmask[tf_indices].astype(_ec.np.int32) @ dmask.astype(_ec.np.int32).T
                use_del = both_del_ok & (joint_del_cnt >= 4)
                corr_hyb = _ec.np.where(use_del, 0.5 * corr_pan + 0.5 * corr_del, corr_pan)
            else:
                corr_hyb = corr_pan
            for k, gi in enumerate(tf_indices):
                corr_hyb[k, gi] = 0.0
            base_w_np = _ec.np.where(_ec.np.abs(corr_hyb) >= r_cut, _ec.np.sign(corr_hyb) * (_ec.np.abs(corr_hyb) - r_cut), 0.0)
            nz_r_np, nz_c_np = _ec.np.nonzero(base_w_np)
            base_corr_entry = {
                "genes_all": genes_all,
                "g2i": g2i,
                "tf_indices": tf_indices,
                "tf_names": tf_names,
                "n_p": n_p,
                "nz_r": nz_r_np.astype(_ec.np.int32),
                "nz_c": nz_c_np.astype(_ec.np.int32),
                "nz_v": base_w_np[nz_r_np, nz_c_np].astype(_ec.np.float64),
            }
            with _ec._TF_MATRIX_LOCK:
                _ec._TF_BASE_CORR_CACHE[base_key] = base_corr_entry
            _ec._load_or_save_tf_base_npz_cache(snap_hash, n_tf_cat, save_payload=base_corr_entry)

    if _ec.HAS_NUMPY:
        assert base_corr_entry is not None
        genes_all = base_corr_entry["genes_all"]
        g2i = base_corr_entry["g2i"]
        tf_indices = base_corr_entry["tf_indices"]
        tf_names = base_corr_entry["tf_names"]
        n_p = int(base_corr_entry["n_p"])
        n_tfs = len(tf_indices)
        n_g = len(genes_all)
        # `[P2-2]` Build CSR (`indptr`, `indices`, `data`) directly from sparse COO + curated TF edges with ZERO `(261, 21000)` dense allocation!
        nz_r_b = base_corr_entry["nz_r"]
        nz_c_b = base_corr_entry["nz_c"]
        nz_v_b = base_corr_entry["nz_v"]
        if len(nz_r_b) > 0:
            row_counts_b = _ec.np.bincount(nz_r_b, minlength=n_tfs)
            base_indptr = _ec.np.empty(n_tfs + 1, dtype=_ec.np.int32)
            base_indptr[0] = 0
            _ec.np.cumsum(row_counts_b, out=base_indptr[1:])
        else:
            base_indptr = _ec.np.zeros(n_tfs + 1, dtype=_ec.np.int32)
        curated_tf_edges_applied = 0
        curated_lineage_edges_applied = 0
        has_curated = len(genes_all) >= 200
        tf_atlas = tf_atlas_cur
        csr_indptr = _ec.np.empty(n_tfs + 1, dtype=_ec.np.int32)
        csr_indptr[0] = 0
        row_idx_chunks: list[Any] = []
        row_val_chunks: list[Any] = []
        nnz_acc = 0
        for k_tf, tf_nm in enumerate(tf_names):
            r_lo = int(base_indptr[k_tf])
            r_hi = int(base_indptr[k_tf + 1])
            c_slice = nz_c_b[r_lo:r_hi]
            v_slice = nz_v_b[r_lo:r_hi]
            cur_list = tf_atlas.tf_regulon_by_tf.get(tf_nm, ()) if has_curated else ()
            if not cur_list:
                if r_hi > r_lo:
                    row_idx_chunks.append(c_slice)
                    row_val_chunks.append(v_slice)
                    nnz_acc += r_hi - r_lo
                csr_indptr[k_tf + 1] = nnz_acc
                continue
            row_map = dict(zip(c_slice.tolist(), v_slice.tolist())) if r_hi > r_lo else {}
            for dst_nm, w_cur in cur_list:
                tier_lbl, _pmid_lbl = tf_atlas.tf_edge_provenance.get((tf_nm, dst_nm), ("collecTRI_dorothea_trrust_core", ""))
                if exclude_lineage_specific_edges and tier_lbl.startswith("lineage_specific"):
                    continue
                j_dst = g2i.get(dst_nm)
                if j_dst is not None and j_dst != tf_indices[k_tf]:
                    prev_w = float(row_map.get(j_dst, 0.0))
                    new_w = (0.72 * w_cur + 0.28 * prev_w) if prev_w != 0.0 else (0.72 * w_cur)
                    if new_w != 0.0:
                        row_map[j_dst] = new_w
                    else:
                        row_map.pop(j_dst, None)
                    curated_tf_edges_applied += 1
                    if tier_lbl.startswith("lineage_specific"):
                        curated_lineage_edges_applied += 1
            if row_map:
                s_cols = sorted(row_map)
                row_idx_chunks.append(_ec.np.asarray(s_cols, dtype=_ec.np.int32))
                row_val_chunks.append(_ec.np.asarray([row_map[c_j] for c_j in s_cols], dtype=_ec.np.float64))
                nnz_acc += len(s_cols)
            csr_indptr[k_tf + 1] = nnz_acc
        if row_idx_chunks:
            csr_indices = _ec.np.concatenate(row_idx_chunks)
            csr_data = _ec.np.concatenate(row_val_chunks)
            denom: Any = _ec.np.bincount(csr_indices, weights=_ec.np.abs(csr_data), minlength=n_g).astype(_ec.np.float64) + 0.35
        else:
            csr_indices = _ec.np.empty(0, dtype=_ec.np.int32)
            csr_data = _ec.np.empty(0, dtype=_ec.np.float64)
            denom = _ec.np.full(n_g, 0.35, dtype=_ec.np.float64)
        weights: Any = _ec._SparseCsrTfMatrix(n_tfs, n_g, csr_indptr, csr_indices, csr_data)
    else:
        def _py_znorm_masked(
            rows_mat: list[list[float]], rows_mask: list[list[bool]], min_obs: int
        ) -> tuple[list[list[float]], list[bool], list[int]]:
            m_cols = max(1, len(rows_mat[0]))
            z_out: list[list[float]] = []
            ok_out: list[bool] = []
            cnt_out: list[int] = []
            for rvec, mvec in zip(rows_mat, rows_mask):
                obs_vals = [x for x, ob in zip(rvec, mvec) if ob]
                cnt_v = len(obs_vals)
                cnt_out.append(cnt_v)
                if cnt_v < min_obs:
                    z_out.append([0.0] * m_cols)
                    ok_out.append(False)
                    continue
                mu = sum(obs_vals) / cnt_v
                sd = math.sqrt(sum((x - mu) ** 2 for x in obs_vals) / cnt_v)
                if sd > 0.20:
                    z_out.append([((x - mu) / sd) if ob else 0.0 for x, ob in zip(rvec, mvec)])
                    ok_out.append(True)
                else:
                    z_out.append([0.0] * m_cols)
                    ok_out.append(False)
            return z_out, ok_out, cnt_out

        def _py_subset_corr(
            vec_x: list[float], mask_x: list[bool], vec_y: list[float], mask_y: list[bool], min_obs: int
        ) -> tuple[float, bool]:
            xs: list[float] = []
            ys: list[float] = []
            for xv, mx, yv, my in zip(vec_x, mask_x, vec_y, mask_y):
                if mx and my:
                    xs.append(xv)
                    ys.append(yv)
            nj = len(xs)
            if nj < min_obs:
                return 0.0, False
            mux = sum(xs) / nj
            muy = sum(ys) / nj
            sx = math.sqrt(sum((x - mux) ** 2 for x in xs) / nj)
            sy = math.sqrt(sum((y - muy) ** 2 for y in ys) / nj)
            if sx <= 0.20 or sy <= 0.20:
                return 0.0, False
            cov_xy = sum((x - mux) * (y - muy) for x, y in zip(xs, ys)) / nj
            return cov_xy / (sx * sy), True

        z_all_py, ok_all_py, cnt_all_py = _py_znorm_masked(py_mat, py_obs, 6)
        has_del = len(paired_c) >= 4
        if has_del:
            dmat_py = [[py_mat[i][c_col] - py_mat[i][n_col] for c_col, n_col in zip(paired_c, paired_n)] for i in range(n_g)]
            dobs_py = [[py_obs[i][c_col] and py_obs[i][n_col] for c_col, n_col in zip(paired_c, paired_n)] for i in range(n_g)]
            z_del_py, ok_del_py, cnt_del_py = _py_znorm_masked(dmat_py, dobs_py, 4)
            n_del = len(paired_c)
        weights_py = [[0.0] * n_g for _ in range(len(tf_indices))]
        denom_py = [0.35] * n_g
        for k, tf_gi in enumerate(tf_indices):
            if not ok_all_py[tf_gi]:
                continue
            za = z_all_py[tf_gi]
            tf_full_pan = cnt_all_py[tf_gi] == n_p
            zd = z_del_py[tf_gi] if has_del else None
            tf_del_ok = ok_del_py[tf_gi] if has_del else False
            tf_full_del = (cnt_del_py[tf_gi] == n_del) if has_del else False
            w_row = weights_py[k]
            for j in range(n_g):
                if j == tf_gi or not ok_all_py[j]:
                    continue
                if tf_full_pan and cnt_all_py[j] == n_p:
                    cp = sum(za[c] * z_all_py[j][c] for c in range(n_p)) / max(1, n_p)
                else:
                    cp, ok_cp = _py_subset_corr(py_mat[tf_gi], py_obs[tf_gi], py_mat[j], py_obs[j], 6)
                    if not ok_cp:
                        cp = 0.0
                if has_del and tf_del_ok and ok_del_py[j]:
                    if tf_full_del and cnt_del_py[j] == n_del:
                        assert zd is not None
                        cd = sum(zd[c] * z_del_py[j][c] for c in range(n_del)) / n_del
                        ch = 0.5 * cp + 0.5 * cd
                    else:
                        cd, ok_cd = _py_subset_corr(dmat_py[tf_gi], dobs_py[tf_gi], dmat_py[j], dobs_py[j], 4)
                        ch = (0.5 * cp + 0.5 * cd) if ok_cd else cp
                else:
                    ch = cp
                ach = abs(ch)
                if ach >= r_cut:
                    wv = (1.0 if ch > 0 else -1.0) * (ach - r_cut)
                    w_row[j] = wv
                    denom_py[j] += abs(wv)
        curated_tf_edges_applied = 0
        curated_lineage_edges_applied = 0
        if len(genes_all) >= 200:
            tf_atlas = tf_atlas_cur
            for k_tf, tf_nm in enumerate(tf_names):
                w_row_c = weights_py[k_tf]
                for dst_nm, w_cur in tf_atlas.tf_regulon_by_tf.get(tf_nm, ()):
                    tier_lbl, _pmid_lbl = tf_atlas.tf_edge_provenance.get((tf_nm, dst_nm), ("collecTRI_dorothea_trrust_core", ""))
                    if exclude_lineage_specific_edges and tier_lbl.startswith("lineage_specific"):
                        continue
                    j_dst = g2i.get(dst_nm)
                    if j_dst is not None and j_dst != tf_indices[k_tf]:
                        prev_w = w_row_c[j_dst]
                        new_w = (0.72 * w_cur + 0.28 * prev_w) if prev_w != 0.0 else (0.72 * w_cur)
                        denom_py[j_dst] += abs(new_w) - abs(prev_w)
                        w_row_c[j_dst] = new_w
                        curated_tf_edges_applied += 1
                        if tier_lbl.startswith("lineage_specific"):
                            curated_lineage_edges_applied += 1
        weights = weights_py
        denom = denom_py

    model = {
        "genes_all": genes_all,
        "gene_to_idx": g2i,
        "tf_names": tf_names,
        "weights": weights,
        "denom": denom,
        "profile_count": n_p,
        "curatedSignedEdgesApplied": curated_tf_edges_applied,
        "curatedLineageSpecificEdgesApplied": curated_lineage_edges_applied,
        "excludeLineageSpecificEdges": bool(exclude_lineage_specific_edges),
        "sidecarSha256": tf_atlas_cur.source_sha256,
        "backend": "numpy" if _ec.HAS_NUMPY else "pure_python",
    }
    with _ec._TF_MATRIX_LOCK:
        _ec._TF_MATRIX_CACHE[cache_key] = model
    return model


def _compute_continuous_tf_drive(
    fc1: float,
    direct_share: float,
) -> tuple[float, str]:
    """Continuous, monotone-in-`fc1`, affine-in-`direct_share` TF cascade drive eliminating step discontinuities at `1e-6` and `0.15`."""
    abs_fc = abs(fc1)
    if abs_fc <= 1e-4:
        return 0.0, "inactive"
    a_dir = max(0.0, min(1.0, float(direct_share)))
    ramp_dir = min(1.0, max(0.0, (abs_fc - 1e-4) / 1e-4))
    g_dir = ramp_dir * math.tanh(fc1 / 0.35)
    if abs_fc <= 0.10:
        g_ind = 0.0
    else:
        ramp_ind = min(1.0, (abs_fc - 0.10) / 0.05)
        g_ind = ramp_ind * 0.25 * math.tanh(fc1 / 0.45)
    drive = a_dir * g_dir + (1.0 - a_dir) * g_ind
    if abs(drive) <= 1e-12:
        return 0.0, "inactive"
    role = "direct_target_TF" if a_dir >= 0.5 else ("mixed_isoform_TF" if a_dir > 1e-6 else "indirect_Ago2_TF")
    return drive, role


def _bound_continuous_tf_drive_box(
    fc_lo: float,
    fc_hi: float,
    share_lo: float,
    share_hi: float,
    sign_mult: float = 1.0,
) -> tuple[float, float]:
    """Exact global min/max of `a * g_dir(x) + (1 - a) * g_ind(x)` over `[share_lo, share_hi] x [fc_lo, fc_hi]`.

    Because `h(a, x)` is affine in `a in [0, 1]` for every fixed `x` and non-decreasing in `x` for every fixed `a in [0, 1]`,
    its exact extrema on any rectangle `[a_min, a_max] x [x_min, x_max]` are attained at the 4 corners!
    """
    a0 = max(0.0, min(1.0, float(share_lo)))
    a1 = max(a0, min(1.0, float(share_hi)))
    x0 = float(min(fc_lo, fc_hi))
    x1 = float(max(fc_lo, fc_hi))
    vals = [
        _ec._compute_continuous_tf_drive(xv, av)[0] * sign_mult
        for av in (a0, a1)
        for xv in (x0, x1)
    ]
    return min(vals), max(vals)


def propagate_tf_cascade(
    db_path: Path,
    primary_log2fc: dict[str, float],
    baseline_tpm: dict[str, float],
    direct_target_genes: set[str],
    eta: float,
    *,
    tf_control_mode: str = "normal",
    direct_target_shares: dict[str, float] | None = None,
    masked_tf_drivers: set[str] | None = None,
    exclude_lineage_specific_edges: bool = True,
    conn: sqlite3.Connection | None = None,
) -> tuple[dict[str, float], list[dict[str, Any]], dict[str, Any]]:
    """Propagate Stage-1 primary TF shifts across the cross-profile TF co-expression network (with status diagnostics)."""
    ctrl_mode = (tf_control_mode or "normal").strip().lower()
    if ctrl_mode not in {"normal", "sign_flipped", "zero_tf"}:
        raise ValueError("tfCascadeControl must be 'normal', 'sign_flipped', or 'zero_tf'.")

    base_diag: dict[str, Any] = {
        "requestedEta": round(float(eta), 4),
        "controlMode": ctrl_mode,
        "maskedTfDrivers": sorted(masked_tf_drivers) if masked_tf_drivers else [],
        "excludeLineageSpecificEdges": bool(exclude_lineage_specific_edges),
        "backend": "numpy" if _ec.HAS_NUMPY else "pure_python",
        "edgeSource": "cross_profile_coexpression_proxy (associative; requires ChIP-seq / TF perturbation validation)",
        "status": "disabled_by_mode",
        "activeDriversCount": 0,
        "affectedGenesCount": 0,
    }
    if eta <= 0.0 or ctrl_mode == "zero_tf":
        if ctrl_mode == "zero_tf" and eta > 0.0:
            base_diag["status"] = "zeroed_by_control_mode"
        return {}, [], base_diag

    model = _ec.get_tf_coregulation_model(
        db_path,
        conn=conn,
        exclude_lineage_specific_edges=exclude_lineage_specific_edges,
    )
    if model is None:
        base_diag["status"] = "insufficient_reference_profiles"
        return {}, [], base_diag

    tf_names: list[str] = model["tf_names"]
    weights = model["weights"]
    denom = model["denom"]
    g2i: dict[str, int] = model["gene_to_idx"]
    sign_mult = -1.0 if ctrl_mode == "sign_flipped" else 1.0
    masked_tf_norm = {_ec.normalize_gene_symbol(t_m) for t_m in (masked_tf_drivers or ()) if _ec.normalize_gene_symbol(t_m)}

    def _eff_tf_share(tf_sym: str) -> float:
        if direct_target_shares is not None and tf_sym in direct_target_shares:
            return max(0.0, min(1.0, float(direct_target_shares[tf_sym])))
        return 1.0 if tf_sym in direct_target_genes else 0.0

    active_drivers: list[dict[str, Any]] = []
    if _ec.HAS_NUMPY and isinstance(weights, _ec._SparseCsrTfMatrix):
        active_sp_drives: list[tuple[int, float]] = []
        for k, tf in enumerate(tf_names):
            if masked_tf_norm and _ec.normalize_gene_symbol(tf) in masked_tf_norm:
                continue
            fc1 = float(primary_log2fc.get(tf, 0.0))
            tpm_val = float(baseline_tpm.get(tf, 0.0))
            if abs(fc1) <= 1e-4 or tpm_val < 1.5:
                continue
            drive, role = _ec._compute_continuous_tf_drive(fc1, _eff_tf_share(tf))
            if drive == 0.0:
                continue
            drv_signed = drive * sign_mult
            active_sp_drives.append((k, drv_signed))
            downstream_n = weights.count_row_abs_gt(k, 0.05)
            active_drivers.append(
                {
                    "Gene_Symbol": tf,
                    "role": role,
                    "primaryLog2Fc": round(fc1, 5),
                    "baselineTpm": round(tpm_val, 2),
                    "downstreamNetworkTargets": downstream_n,
                }
            )
        if not active_sp_drives:
            base_diag["status"] = "no_direct_tf_shifted"
            return {}, [], base_diag
        sec_vec: Any = _ec.np.zeros(weights.n_cols, dtype=_ec.np.float64)
        for k_act, drv_act in active_sp_drives:
            p_lo = int(weights.indptr[k_act])
            p_hi = int(weights.indptr[k_act + 1])
            if p_hi > p_lo:
                sec_vec[weights.indices[p_lo:p_hi]] += drv_act * weights.data[p_lo:p_hi]
        sec_vec /= denom
    elif _ec.HAS_NUMPY and isinstance(weights, _ec.np.ndarray):
        tf_drive = _ec.np.zeros(len(tf_names), dtype=_ec.np.float64)
        for k, tf in enumerate(tf_names):
            if masked_tf_norm and _ec.normalize_gene_symbol(tf) in masked_tf_norm:
                continue
            fc1 = float(primary_log2fc.get(tf, 0.0))
            tpm_val = float(baseline_tpm.get(tf, 0.0))
            if abs(fc1) <= 1e-4 or tpm_val < 1.5:
                continue
            drive, role = _ec._compute_continuous_tf_drive(fc1, _eff_tf_share(tf))
            if drive == 0.0:
                continue
            tf_drive[k] = drive * sign_mult
            downstream_n = int(_ec.np.sum(_ec.np.abs(weights[k]) > 0.05))
            active_drivers.append(
                {
                    "Gene_Symbol": tf,
                    "role": role,
                    "primaryLog2Fc": round(fc1, 5),
                    "baselineTpm": round(tpm_val, 2),
                    "downstreamNetworkTargets": downstream_n,
                }
            )
        if not _ec.np.any(tf_drive != 0.0):
            base_diag["status"] = "no_direct_tf_shifted"
            return {}, [], base_diag
        sec_vec: Any = (tf_drive @ weights) / denom
    else:
        tf_drive_py: dict[int, float] = {}
        for k, tf in enumerate(tf_names):
            if masked_tf_norm and _ec.normalize_gene_symbol(tf) in masked_tf_norm:
                continue
            fc1 = float(primary_log2fc.get(tf, 0.0))
            tpm_val = float(baseline_tpm.get(tf, 0.0))
            if abs(fc1) <= 1e-4 or tpm_val < 1.5:
                continue
            drive, role = _ec._compute_continuous_tf_drive(fc1, _eff_tf_share(tf))
            if drive == 0.0:
                continue
            tf_drive_py[k] = drive * sign_mult
            downstream_n = sum(1 for wv in weights[k] if abs(wv) > 0.05)
            active_drivers.append(
                {
                    "Gene_Symbol": tf,
                    "role": role,
                    "primaryLog2Fc": round(fc1, 5),
                    "baselineTpm": round(tpm_val, 2),
                    "downstreamNetworkTargets": downstream_n,
                }
            )
        if not tf_drive_py:
            base_diag["status"] = "no_direct_tf_shifted"
            return {}, [], base_diag
        n_all = len(model["genes_all"])
        sec_vec = [0.0] * n_all
        for k_idx, drv in tf_drive_py.items():
            w_row = weights[k_idx]
            for j in range(n_all):
                if w_row[j] != 0.0:
                    sec_vec[j] += drv * w_row[j]
        for j in range(n_all):
            sec_vec[j] /= denom[j]

    active_drivers.sort(key=lambda item: (-abs(float(item["primaryLog2Fc"])), str(item["Gene_Symbol"])))
    cascade_delta: dict[str, float] = {}
    for gene, tpm_val in baseline_tpm.items():
        if float(tpm_val) < 1.0:
            continue
        gi = g2i.get(gene)
        if gi is None:
            continue
        delta = eta * float(sec_vec[gi])
        if abs(delta) >= 1e-5:
            cascade_delta[gene] = delta

    base_diag["status"] = "applied_sign_flipped_control" if ctrl_mode == "sign_flipped" else "applied"
    base_diag["activeDriversCount"] = len(active_drivers)
    base_diag["affectedGenesCount"] = len(cascade_delta)
    return cascade_delta, active_drivers[:15], base_diag

