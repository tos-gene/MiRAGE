"""Typed Python SDK (`MirageEngine`) with Cell-State `AnnData` Competition Fields for Single-Cell & Spatial Pipelines (`D-05`, `P4-04`)."""
from __future__ import annotations

import csv
import io
import math
import os
import sqlite3
import tempfile
from pathlib import Path
from typing import Any

from mirage_core import MODEL_VERSION
from mirage_core.presets import (
    DEFAULT_CANONICAL_PRESET_ID,
    SIGNATURE_DISCOVERY_SHOWCASES,
    V1_23_CALIBRATED_PRESET,
    resolve_preset_options,
)
from mirage_core.protocol_card import build_wetlab_protocol_card

try:
    import numpy as _np  # type: ignore
except ImportError:  # pragma: no cover
    _np = None  # type: ignore


# D-04 (v1.23.2): Curated human primary cell-lineage small-RNA baseline atlas (McCall et al. NAR 2017 / FANTOM5 de Rie et al. Nat Biotechnol 2017)
# Enables immediate single-cell / spatial competition-field rewiring (`mirna_by_group="auto_lineage_atlas"`) even when paired sRNA-seq is unmeasured!
CELL_LINEAGE_SMALL_RNA_ATLAS: dict[str, dict[str, float]] = {
    "hepatocyte": {
        "hsa-miR-122-5p": 68000.0,
        "hsa-miR-192-5p": 8500.0,
        "hsa-let-7a-5p": 4800.0,
        "hsa-miR-21-5p": 4200.0,
        "hsa-miR-148a-3p": 3600.0,
        "hsa-miR-26a-5p": 2900.0,
        "hsa-miR-30a-5p": 2400.0,
        "hsa-miR-22-3p": 2100.0,
    },
    "stellate_fibroblast": {
        "hsa-miR-21-5p": 26000.0,
        "hsa-let-7a-5p": 14000.0,
        "hsa-miR-29a-3p": 11000.0,
        "hsa-miR-199a-5p": 8500.0,
        "hsa-miR-143-3p": 8200.0,
        "hsa-miR-145-5p": 7600.0,
        "hsa-miR-221-3p": 4800.0,
    },
    "macrophage_myeloid": {
        "hsa-miR-21-5p": 22000.0,
        "hsa-miR-146a-5p": 15000.0,
        "hsa-miR-155-5p": 12000.0,
        "hsa-miR-223-3p": 16500.0,
        "hsa-miR-142-3p": 11000.0,
        "hsa-let-7a-5p": 7500.0,
        "hsa-miR-16-5p": 5500.0,
    },
    "t_lymphocyte": {
        "hsa-miR-142-3p": 24000.0,
        "hsa-miR-150-5p": 21000.0,
        "hsa-miR-16-5p": 11500.0,
        "hsa-miR-155-5p": 7800.0,
        "hsa-let-7a-5p": 7200.0,
        "hsa-miR-21-5p": 6500.0,
        "hsa-miR-17-5p": 4800.0,
    },
    "b_lymphocyte": {
        "hsa-miR-150-5p": 23000.0,
        "hsa-miR-142-3p": 18000.0,
        "hsa-miR-155-5p": 13500.0,
        "hsa-miR-16-5p": 11000.0,
        "hsa-miR-181a-5p": 8200.0,
        "hsa-let-7a-5p": 6500.0,
    },
    "endothelial": {
        "hsa-miR-126-3p": 32000.0,
        "hsa-miR-21-5p": 13000.0,
        "hsa-let-7a-5p": 11500.0,
        "hsa-miR-222-3p": 7500.0,
        "hsa-miR-23a-3p": 6800.0,
        "hsa-miR-92a-3p": 6200.0,
    },
    "epithelial": {
        "hsa-miR-200c-3p": 18500.0,
        "hsa-miR-200b-3p": 11000.0,
        "hsa-miR-205-5p": 9500.0,
        "hsa-miR-21-5p": 14000.0,
        "hsa-let-7a-5p": 12000.0,
        "hsa-miR-141-3p": 8500.0,
    },
    "neural": {
        "hsa-miR-124-3p": 34000.0,
        "hsa-miR-9-5p": 18000.0,
        "hsa-let-7a-5p": 14000.0,
        "hsa-miR-128-3p": 9500.0,
        "hsa-miR-132-3p": 6200.0,
    },
    # Empirical cancer & experimental cell-line small-RNA reference profiles (`GSE303781` HeLa, `GSE196460` HEK293T, CCLE/FANTOM5; `P0-5`)
    "hela": {
        "hsa-miR-21-5p": 36500.0,
        "hsa-let-7a-5p": 21500.0,
        "hsa-let-7f-5p": 14200.0,
        "hsa-let-7b-5p": 9800.0,
        "hsa-miR-92a-3p": 8600.0,
        "hsa-miR-16-5p": 7400.0,
        "hsa-miR-27b-3p": 6100.0,
        "hsa-miR-24-3p": 5400.0,
        "hsa-miR-23a-3p": 4800.0,
    },
    "hek293t": {
        "hsa-miR-92a-3p": 28500.0,
        "hsa-miR-19b-3p": 15400.0,
        "hsa-miR-17-5p": 13800.0,
        "hsa-miR-20a-5p": 11600.0,
        "hsa-miR-18a-5p": 9400.0,
        "hsa-miR-10a-5p": 8200.0,
        "hsa-miR-222-3p": 5600.0,
        "hsa-let-7a-5p": 2900.0,
        "hsa-miR-16-5p": 4600.0,
    },
    "hek293ft": {
        "hsa-miR-92a-3p": 28500.0,
        "hsa-miR-19b-3p": 15400.0,
        "hsa-miR-17-5p": 13800.0,
        "hsa-miR-20a-5p": 11600.0,
        "hsa-miR-18a-5p": 9400.0,
        "hsa-miR-10a-5p": 8200.0,
        "hsa-miR-222-3p": 5600.0,
        "hsa-let-7a-5p": 2900.0,
        "hsa-miR-16-5p": 4600.0,
    },
    "hepg2": {
        "hsa-miR-21-5p": 29000.0,
        "hsa-miR-192-5p": 17500.0,
        "hsa-miR-122-5p": 11200.0,
        "hsa-let-7a-5p": 9400.0,
        "hsa-miR-92a-3p": 8100.0,
        "hsa-miR-148a-3p": 6800.0,
        "hsa-miR-26a-5p": 5200.0,
    },
    "k562": {
        "hsa-miR-92a-3p": 26000.0,
        "hsa-miR-17-5p": 16800.0,
        "hsa-miR-20a-5p": 14500.0,
        "hsa-miR-19b-3p": 12200.0,
        "hsa-miR-25-3p": 9800.0,
        "hsa-miR-142-3p": 8400.0,
        "hsa-let-7a-5p": 2100.0,
    },
    "hct116": {
        "hsa-miR-21-5p": 31000.0,
        "hsa-miR-200c-3p": 16500.0,
        "hsa-miR-92a-3p": 13400.0,
        "hsa-let-7a-5p": 10800.0,
        "hsa-miR-192-5p": 9200.0,
        "hsa-miR-17-5p": 7600.0,
        "hsa-miR-20a-5p": 6500.0,
    },
}


def resolve_lineage_mirna_profile(group_label: str) -> dict[str, float]:
    """Match a single-cell `cell_type` or cell-line annotation to `CELL_LINEAGE_SMALL_RNA_ATLAS` (`D-04`, `P0-5`)."""
    low = str(group_label or "").strip().lower().replace("-", "_").replace(" ", "_")
    if low in CELL_LINEAGE_SMALL_RNA_ATLAS:
        return dict(CELL_LINEAGE_SMALL_RNA_ATLAS[low])
    keyword_rules = (
        (("hela",), "hela"),
        (("hek293", "293t", "293ft"), "hek293t"),
        (("hepg2",), "hepg2"),
        (("k562",), "k562"),
        (("hct116",), "hct116"),
        (("hep", "parenchym"), "hepatocyte"),
        (("stellate", "hsc", "fibro", "mesench", "stroma", "myofib"), "stellate_fibroblast"),
        (("macro", "mono", "kupffer", "myeloid", "microglia", "dc", "dendrit", "neutro"), "macrophage_myeloid"),
        (("t_cell", "tcell", "cd4", "cd8", "treg", "nk", "lympho"), "t_lymphocyte"),
        (("b_cell", "bcell", "plasma"), "b_lymphocyte"),
        (("endo", "vasc", "lsec", "sinusoid"), "endothelial"),
        (("neur", "astro", "oligo", "glia"), "neural"),
        (("epi", "cholang", "duct", "kerat", "entero", "luminal", "basal"), "epithelial"),
    )
    for toks, key in keyword_rules:
        if any(tok in low for tok in toks):
            return dict(CELL_LINEAGE_SMALL_RNA_ATLAS[key])
    return dict(CELL_LINEAGE_SMALL_RNA_ATLAS["epithelial"])


_AUTO_SYMBOL_COLUMNS: tuple[str, ...] = (
    "gene_symbol",
    "gene_symbols",
    "feature_name",
    "gene_name",
    "Symbol",
    "symbol",
    "hgnc_symbol",
)


def _resolve_anndata_var_symbols(var_src: Any, var_names_src: Any, gene_symbol_col: str | None = None) -> list[str]:
    """Resolve HGNC symbols cleanly, auto-detecting `ENSG0000...` `var_names` when `var` carries a symbol column (`E-05`)."""
    if gene_symbol_col and var_src is not None and gene_symbol_col in var_src:
        return [str(x).strip().upper() for x in list(var_src[gene_symbol_col])]
    raw_names = [str(x).strip() for x in list(var_names_src)]
    if raw_names and var_src is not None:
        head = raw_names[: min(64, len(raw_names))]
        ensg_cnt = sum(1 for x in head if x.upper().startswith("ENSG0"))
        if ensg_cnt > len(head) // 2:
            for cand_col in _AUTO_SYMBOL_COLUMNS:
                if cand_col in var_src:
                    cand_vals = [str(x).strip() for x in list(var_src[cand_col])]
                    if len(cand_vals) == len(raw_names) and any(cand_vals):
                        return [(cv or rn).upper() for cv, rn in zip(cand_vals, raw_names)]
    return [x.upper() for x in raw_names]


def _default_db_path() -> Path:
    env_db = os.environ.get("MIRAGE_DB")
    if env_db:
        return Path(env_db).expanduser().resolve()
    cwd_db = Path.cwd() / "data" / "reference.sqlite"
    if cwd_db.exists():
        return cwd_db.resolve()
    repo_root = Path(__file__).resolve().parents[1]
    local_db = repo_root / "data" / "reference.sqlite"
    if local_db.exists():
        return local_db
    parent_db = repo_root.parent / "data" / "reference.sqlite"
    if parent_db.exists():
        return parent_db
    xdg_data = os.environ.get("XDG_DATA_HOME")
    xdg_db = (Path(xdg_data) if xdg_data else (Path.home() / ".local" / "share")) / "mirage" / "reference.sqlite"
    if xdg_db.exists():
        return xdg_db.resolve()
    if "site-packages" in repo_root.parts or "dist-packages" in repo_root.parts:
        return cwd_db
    return local_db


def _pure_median(vals: list[float]) -> float:
    if not vals:
        return 0.0
    sv = sorted(vals)
    n = len(sv)
    mid = n // 2
    return sv[mid] if (n % 2 == 1) else 0.5 * (sv[mid - 1] + sv[mid])


def _looks_like_log1p_matrix(mat: Any, uns_dict: dict[str, Any] | None = None) -> tuple[bool, float | None]:
    """Detect Scanpy/Seurat `log1p`-transformed matrices so linear molar stoichiometry is never distorted (`P4-04`, `P0-4`)."""
    if isinstance(uns_dict, dict) and "log1p" in uns_dict and isinstance(uns_dict["log1p"], dict):
        raw_base = uns_dict["log1p"].get("base")
        return True, (float(raw_base) if raw_base is not None else None)

    if hasattr(mat, "data") and hasattr(mat, "indptr") and hasattr(mat, "indices"):
        n_r = int(mat.shape[0]) if getattr(mat, "shape", None) else 0
        n_c = int(mat.shape[1]) if getattr(mat, "shape", None) and len(mat.shape) > 1 else 0
        sub_r = min(64, n_r)
        indptr = mat.indptr
        indices = mat.indices
        data_arr = mat.data
        fmt_s = str(getattr(mat, "format", "")).lower()
        is_csc = (fmt_s == "csc") or (fmt_s != "csr" and len(indptr) == n_c + 1 and n_c != n_r)
        if is_csc:
            sample_vals: list[float] = []
            row_sums_l = [0.0] * sub_r
            if _np is not None:
                indptr_np_chk = _np.asarray(indptr)
                indices_np_chk = _np.asarray(indices)
                data_np_chk = _np.asarray(data_arr, dtype=_np.float64)
                for cj in range(n_c):
                    p0, p1 = int(indptr_np_chk[cj]), int(indptr_np_chk[cj + 1])
                    if p1 <= p0:
                        continue
                    col_idx_s = indices_np_chk[p0:p1]
                    # CSC row indices are sorted within each column in standard SciPy/AnnData CSC; binary-search `sub_r` (`O(n_c log(nnz/n_c))`)
                    if col_idx_s.size == 1 or int(col_idx_s[0]) <= int(col_idx_s[-1]):
                        if int(col_idx_s[0]) >= sub_r:
                            continue
                        p_end = p0 + int(_np.searchsorted(col_idx_s, sub_r, side="left"))
                        r_sl = indices_np_chk[p0:p_end]
                        v_sl = data_np_chk[p0:p_end]
                    else:
                        m_sub = (col_idx_s >= 0) & (col_idx_s < sub_r)
                        r_sl = col_idx_s[m_sub]
                        v_sl = data_np_chk[p0:p1][m_sub]
                    pos_m = (r_sl >= 0) & (v_sl > 0.0)
                    if _np.any(pos_m):
                        r_pos = r_sl[pos_m]
                        v_pos = v_sl[pos_m]
                        if len(sample_vals) < 65536:
                            sample_vals.extend(v_pos.tolist())
                        for ri_k, vv_k in zip(r_pos.tolist(), v_pos.tolist()):
                            row_sums_l[int(ri_k)] += float(vv_k)
            else:
                for cj in range(n_c):
                    p0, p1 = int(indptr[cj]), int(indptr[cj + 1])
                    for p in range(p0, p1):
                        ri = int(indices[p])
                        if 0 <= ri < sub_r:
                            vv = float(data_arr[p])
                            if vv > 0.0:
                                sample_vals.append(vv)
                                row_sums_l[ri] += vv
            if not sample_vals:
                return False, None
            max_v = max(sample_vals)
            has_frac = any(abs(v - round(v)) > 1e-4 for v in sample_vals)
            med_sum = _pure_median(row_sums_l)
            if has_frac and 0.5 < max_v <= 16.5 and med_sum < 9_500.0:
                return True, None
            return False, None
        end_nz = int(indptr[sub_r]) if len(indptr) > sub_r else len(data_arr)
        if _np is not None:
            pos = _np.asarray(data_arr[:end_nz], dtype=_np.float64)
            pos = pos[pos > 0.0]
            if pos.size == 0:
                return False, None
            max_v = float(pos.max())
            has_frac = bool(_np.any(_np.abs(pos - _np.round(pos)) > 1e-4))
        else:
            pos_l = [float(v) for v in list(data_arr[:end_nz]) if float(v) > 0.0]
            if not pos_l:
                return False, None
            max_v = max(pos_l)
            has_frac = any(abs(v - round(v)) > 1e-4 for v in pos_l)
        row_sums_l = [
            math.fsum(float(v) for v in data_arr[int(indptr[r]) : int(indptr[r + 1])] if float(v) > 0.0)
            for r in range(sub_r)
        ]
        med_sum = _pure_median(row_sums_l)
        if has_frac and 0.5 < max_v <= 16.5 and med_sum < 9_500.0:
            return True, None
        return False, None

    if hasattr(mat, "row") and hasattr(mat, "col") and hasattr(mat, "data"):
        n_r = int(mat.shape[0]) if getattr(mat, "shape", None) else 0
        sub_r = min(64, max(1, n_r))
        sample_vals_coo: list[float] = []
        row_sums_coo = [0.0] * sub_r
        if _np is not None:
            r_np_coo = _np.asarray(mat.row)
            d_np_coo = _np.asarray(mat.data, dtype=_np.float64)
            nnz_coo = int(r_np_coo.shape[0])
            step_coo = 1_048_576
            for i0_c in range(0, nnz_coo, step_coo):
                i1_c = min(nnz_coo, i0_c + step_coo)
                r_ch = r_np_coo[i0_c:i1_c]
                d_ch = d_np_coo[i0_c:i1_c]
                m_ch = (r_ch >= 0) & (r_ch < sub_r) & (d_ch > 0.0)
                if _np.any(m_ch):
                    r_hit = r_ch[m_ch]
                    v_hit = d_ch[m_ch]
                    if len(sample_vals_coo) < 65536:
                        sample_vals_coo.extend(v_hit.tolist())
                    sums_ch = _np.bincount(r_hit.astype(_np.int64, copy=False), weights=v_hit, minlength=sub_r)
                    for k_sr in range(sub_r):
                        row_sums_coo[k_sr] += float(sums_ch[k_sr])
        else:
            for r_i, v_raw in zip(mat.row, mat.data):
                ri = int(r_i)
                if 0 <= ri < sub_r:
                    vv = float(v_raw)
                    if vv > 0.0:
                        sample_vals_coo.append(vv)
                        row_sums_coo[ri] += vv
        if not sample_vals_coo:
            return False, None
        max_v = max(sample_vals_coo)
        has_frac = any(abs(v - round(v)) > 1e-4 for v in sample_vals_coo)
        med_sum = _pure_median(row_sums_coo)
        if has_frac and 0.5 < max_v <= 16.5 and med_sum < 9_500.0:
            return True, None
        return False, None

    if _np is not None:
        sample = mat[: min(64, mat.shape[0]), :] if getattr(mat, "ndim", 0) == 2 and mat.shape[0] > 0 else mat
        arr = _np.asarray(sample, dtype=_np.float64)
        if arr.size == 0:
            return False, None
        pos = arr[arr > 0.0]
        if pos.size == 0:
            return False, None
        max_v = float(pos.max())
        has_frac = bool(_np.any(_np.abs(pos - _np.round(pos)) > 1e-4))
        row_sums = arr.sum(axis=1) if arr.ndim == 2 else _np.array([float(arr.sum())])
        med_sum = float(_np.median(row_sums)) if row_sums.size else 0.0
        if has_frac and 0.5 < max_v <= 16.5 and med_sum < 9_500.0:
            return True, None
        return False, None

    rows_py = list(mat)[:64] if isinstance(mat, (list, tuple)) else []
    if not rows_py:
        return False, None
    if not isinstance(rows_py[0], (list, tuple)):
        rows_py = [rows_py]
    pos_py = [float(x) for row in rows_py for x in row if float(x) > 0.0]
    if not pos_py:
        return False, None
    max_v = max(pos_py)
    has_frac = any(abs(v - round(v)) > 1e-4 for v in pos_py)
    med_sum = _pure_median([math.fsum(max(0.0, float(x)) for x in row) for row in rows_py])
    if has_frac and 0.5 < max_v <= 16.5 and med_sum < 9_500.0:
        return True, None
    return False, None


def extract_expression_from_anndata(
    adata: Any,
    *,
    groupby: str | None = None,
    group_value: str | None = None,
    layer: str | None = None,
    gene_symbol_col: str | None = None,
    strict_linear: bool = False,
) -> dict[str, float]:
    """Convert an `AnnData` object (or cell-type group) into a linear CPM/TPM `{GENE: abundance}` dict (`D-05`, `P4-04`, `P0-4`).

    Automatically prefers `adata.layers["counts"]` when `layer is None` and `adata.X` is `log1p`-transformed, or inverts
    `expm1` per cell BEFORE averaging across cells (preventing Jensen's inequality distortion of molar ratios!).
    Works identically with NumPy or in pure-Python fallback mode (`sys.modules['numpy'] = None`) without calling `.toarray()`.
    """
    uns_d = getattr(adata, "uns", None)
    layers_d = getattr(adata, "layers", None) or {}
    used_raw_obj = False
    log_base: float | None = None
    needs_expm1 = False

    if layer is not None:
        mat = layers_d[layer]
    else:
        mat = adata.X
        is_log, log_base = _looks_like_log1p_matrix(mat, uns_d if isinstance(uns_d, dict) else None)
        if is_log:
            if "counts" in layers_d:
                mat = layers_d["counts"]
            elif getattr(adata, "raw", None) is not None and getattr(adata.raw, "X", None) is not None:
                raw_is_log, _ = _looks_like_log1p_matrix(adata.raw.X, None)
                if not raw_is_log:
                    mat = adata.raw.X
                    used_raw_obj = True
                elif strict_linear:
                    raise ValueError(
                        "Detected log1p-normalized AnnData.X without linear 'counts' layer; pass layer='counts' or strict_linear=False."
                    )
                else:
                    needs_expm1 = True
            elif strict_linear:
                raise ValueError(
                    "Detected log1p-normalized AnnData.X without linear 'counts' layer; pass layer='counts' or strict_linear=False."
                )
            else:
                needs_expm1 = True

    row_indices_sel: list[int] | None = None
    if groupby is not None and group_value is not None:
        obs_vals = [str(v) for v in list(adata.obs[groupby])]
        row_indices_sel = [i for i, v in enumerate(obs_vals) if v == str(group_value)]
        if not row_indices_sel:
            raise ValueError(f"Group {group_value!r} not found in adata.obs[{groupby!r}].")
        if _np is not None and not isinstance(mat, (list, tuple)):
            mask = _np.array([v == str(group_value) for v in obs_vals], dtype=bool)
            mat = mat[mask, :]
            row_indices_sel = None

    # E-05 / P0-4: True O(nnz) sparse CSR `expm1` & column mean (`48 GB -> <50 MB`, zero `.toarray()` in both NumPy & pure Python!)
    is_sparse = hasattr(mat, "tocsr") or (hasattr(mat, "data") and hasattr(mat, "indptr") and hasattr(mat, "indices"))
    if is_sparse:
        csr = mat.tocsr() if hasattr(mat, "tocsr") else mat
        n_cols = int(csr.shape[1])
        if _np is not None and row_indices_sel is None:
            n_rows = max(1, int(csr.shape[0]))
            nnz_cnt = int(getattr(csr, "nnz", len(csr.data)))
            if nnz_cnt == 0:
                arr_list = [0.0] * n_cols
            else:
                nz_vals = _np.asarray(csr.data, dtype=_np.float64)
                if needs_expm1:
                    clipped = _np.clip(nz_vals, 0.0, 30.0)
                    if log_base is not None and log_base > 0.0 and abs(log_base - math.e) > 1e-6:
                        nz_vals = _np.power(log_base, clipped) - 1.0
                    else:
                        nz_vals = _np.expm1(clipped)
                pos_nz = _np.maximum(0.0, nz_vals)
                col_sums = _np.zeros(n_cols, dtype=_np.float64)
                _np.add.at(col_sums, _np.asarray(csr.indices, dtype=_np.int64), pos_nz)
                arr_list = (col_sums / float(n_rows)).tolist()
        else:
            indptr_l = list(csr.indptr)
            indices_l = list(csr.indices)
            data_l = list(csr.data)
            rows_iter = row_indices_sel if row_indices_sel is not None else list(range(int(csr.shape[0])))
            n_rows = max(1, len(rows_iter))
            col_sums_py = [0.0] * n_cols
            use_custom_base = bool(log_base is not None and log_base > 0.0 and abs(log_base - math.e) > 1e-6)
            for r_i in rows_iter:
                for p_k in range(int(indptr_l[r_i]), int(indptr_l[r_i + 1])):
                    v_f = float(data_l[p_k])
                    if needs_expm1:
                        cl_v = min(30.0, max(0.0, v_f))
                        v_f = ((float(log_base) ** cl_v) - 1.0) if use_custom_base else math.expm1(cl_v)  # type: ignore[arg-type]
                    if v_f > 0.0:
                        col_sums_py[int(indices_l[p_k])] += v_f
            arr_list = [cs / float(n_rows) for cs in col_sums_py]
    elif _np is not None:
        dense_sub = _np.asarray(mat, dtype=_np.float64)
        if dense_sub.ndim == 1:
            dense_sub = dense_sub[None, :]
        if row_indices_sel is not None:
            dense_sub = dense_sub[row_indices_sel, :]
        if needs_expm1:
            if log_base is not None and log_base > 0.0 and abs(log_base - math.e) > 1e-6:
                dense_sub = _np.power(log_base, _np.clip(dense_sub, 0.0, 30.0)) - 1.0
            else:
                dense_sub = _np.expm1(_np.clip(dense_sub, 0.0, 30.0))
        arr_list = _np.maximum(0.0, dense_sub).mean(axis=0).ravel().tolist()
    else:
        rows_src = list(mat)
        if rows_src and not isinstance(rows_src[0], (list, tuple)):
            rows_src = [rows_src]
        if row_indices_sel is not None:
            rows_src = [rows_src[i] for i in row_indices_sel]
        n_rows = max(1, len(rows_src))
        n_cols = len(rows_src[0]) if rows_src else 0
        col_sums_py = [0.0] * n_cols
        use_custom_base = bool(log_base is not None and log_base > 0.0 and abs(log_base - math.e) > 1e-6)
        for r_seq in rows_src:
            for c_j, raw_x in enumerate(r_seq):
                v_f = float(raw_x)
                if needs_expm1:
                    cl_v = min(30.0, max(0.0, v_f))
                    v_f = ((float(log_base) ** cl_v) - 1.0) if use_custom_base else math.expm1(cl_v)  # type: ignore[arg-type]
                if v_f > 0.0:
                    col_sums_py[c_j] += v_f
        arr_list = [cs / float(n_rows) for cs in col_sums_py]

    var_src = adata.raw.var if (used_raw_obj and getattr(adata.raw, "var", None) is not None) else getattr(adata, "var", None)
    var_names_src = adata.raw.var_names if (used_raw_obj and getattr(adata.raw, "var_names", None) is not None) else adata.var_names
    names = _resolve_anndata_var_symbols(var_src, var_names_src, gene_symbol_col=gene_symbol_col)
    tot = math.fsum(arr_list) or 1.0
    scale = 1_000_000.0 / tot
    out: dict[str, float] = {}
    for g_raw, val in zip(names, arr_list):
        g = str(g_raw).strip().upper()
        if g and float(val) >= 0.0:
            out[g] = out.get(g, 0.0) + float(val) * scale
    return out


def extract_expression_from_anndata_grouped(
    adata: Any,
    *,
    groupby: str = "cell_type",
    layer: str | None = None,
    gene_symbol_col: str | None = None,
    strict_linear: bool = False,
) -> tuple[dict[str, dict[str, float]], dict[str, float], list[str]]:
    """Single-pass `O(nnz)` multi-cluster pseudobulk TPM & AGO2-effector aggregator (`P2-4`, Reviewer C).

    Handles CSR, CSC (zero `.tocsr()` transpose allocation!), COO, Dense NumPy arrays, and Pure-Python 2D/mock
    matrices in a single pass over non-zeros, applying per-cell `expm1` BEFORE group averaging (preventing Jensen's
    inequality distortion) and matching `extract_expression_from_anndata` to `< 1e-12`.
    Returns `(rna_tpm_by_group, raw_ago2_effector_score_by_group, resolved_var_names)`.
    """
    uns_d = getattr(adata, "uns", None)
    layers_d = getattr(adata, "layers", None) or {}
    used_raw_obj = False
    log_base: float | None = None
    needs_expm1 = False

    if layer is not None:
        mat = layers_d[layer]
    else:
        mat = adata.X
        is_log, log_base = _looks_like_log1p_matrix(mat, uns_d if isinstance(uns_d, dict) else None)
        if is_log:
            if "counts" in layers_d:
                mat = layers_d["counts"]
            elif getattr(adata, "raw", None) is not None and getattr(adata.raw, "X", None) is not None:
                raw_is_log, _ = _looks_like_log1p_matrix(adata.raw.X, None)
                if not raw_is_log:
                    mat = adata.raw.X
                    used_raw_obj = True
                elif strict_linear:
                    raise ValueError(
                        "Detected log1p-normalized AnnData.X without linear 'counts' layer; pass layer='counts' or strict_linear=False."
                    )
                else:
                    needs_expm1 = True
            elif strict_linear:
                raise ValueError(
                    "Detected log1p-normalized AnnData.X without linear 'counts' layer; pass layer='counts' or strict_linear=False."
                )
            else:
                needs_expm1 = True

    obs_vals = [str(v) for v in list(adata.obs[groupby])]
    groups = sorted(set(obs_vals))
    if not groups:
        raise ValueError(f"No groups found in adata.obs[{groupby!r}].")
    grp_to_id = {g: idx for idx, g in enumerate(groups)}
    k_cnt = len(groups)
    n_cells = len(obs_vals)
    cell_gids_py = [grp_to_id[v] for v in obs_vals]
    grp_counts = [0] * k_cnt
    for gid in cell_gids_py:
        grp_counts[gid] += 1

    var_src = adata.raw.var if (used_raw_obj and getattr(adata.raw, "var", None) is not None) else getattr(adata, "var", None)
    var_names_src = adata.raw.var_names if (used_raw_obj and getattr(adata.raw, "var_names", None) is not None) else adata.var_names
    raw_names = _resolve_anndata_var_symbols(var_src, var_names_src, gene_symbol_col=gene_symbol_col)
    n_cols = len(raw_names)

    unique_genes: list[str] = []
    ugene_to_idx: dict[str, int] = {}
    col_to_ugene_py: list[int] = []
    for g_raw in raw_names:
        g_up = str(g_raw).strip().upper()
        if not g_up:
            col_to_ugene_py.append(-1)
        else:
            if g_up not in ugene_to_idx:
                ugene_to_idx[g_up] = len(unique_genes)
                unique_genes.append(g_up)
            col_to_ugene_py.append(ugene_to_idx[g_up])
    u_cnt = len(unique_genes)

    use_custom_base = bool(log_base is not None and log_base > 0.0 and abs(log_base - math.e) > 1e-6)
    has_indptr = hasattr(mat, "data") and hasattr(mat, "indptr") and hasattr(mat, "indices")
    fmt_s = str(getattr(mat, "format", "") or "").lower()

    if _np is not None and u_cnt > 0:
        sums_np = _np.zeros((k_cnt, u_cnt), dtype=_np.float64)
        cell_gids_np = _np.asarray(cell_gids_py, dtype=_np.int64)
        col_ug_np = _np.asarray(col_to_ugene_py, dtype=_np.int64)

        def _tx_np(arr_v: Any) -> Any:
            v64 = _np.asarray(arr_v, dtype=_np.float64)
            if needs_expm1:
                cl = _np.clip(v64, 0.0, 30.0)
                v64 = (_np.power(float(log_base), cl) - 1.0) if use_custom_base else _np.expm1(cl)  # type: ignore[arg-type]
            return _np.maximum(0.0, v64)

        if has_indptr:
            indptr_np = _np.asarray(mat.indptr, dtype=_np.int64)
            indices_np = _np.asarray(mat.indices, dtype=_np.int64)
            data_np = _np.asarray(mat.data, dtype=_np.float64)
            is_csc = (fmt_s == "csc") or (fmt_s != "csr" and len(indptr_np) == n_cols + 1 and n_cells != n_cols)
            if is_csc:
                # Single-pass CSC column scan without `.tocsr()` transpose copy!
                for c_j in range(min(n_cols, len(indptr_np) - 1)):
                    ug = col_to_ugene_py[c_j]
                    if ug < 0:
                        continue
                    p0, p1 = int(indptr_np[c_j]), int(indptr_np[c_j + 1])
                    if p1 <= p0:
                        continue
                    r_idx = indices_np[p0:p1]
                    vals = _tx_np(data_np[p0:p1])
                    sums_np[:, ug] += _np.bincount(cell_gids_np[r_idx], weights=vals, minlength=k_cnt)
            else:
                # Chunked CSR single-pass scan (`8192` cells/chunk -> `< 2 MB` scratch)
                flat_target = sums_np.ravel()
                chunk_r = 8192
                max_r = min(n_cells, len(indptr_np) - 1)
                for r0 in range(0, max_r, chunk_r):
                    r1 = min(max_r, r0 + chunk_r)
                    p0, p1 = int(indptr_np[r0]), int(indptr_np[r1])
                    if p1 <= p0:
                        continue
                    row_counts = _np.diff(indptr_np[r0 : r1 + 1])
                    r_gids = _np.repeat(cell_gids_np[r0:r1], row_counts)
                    u_cols = col_ug_np[indices_np[p0:p1]]
                    vals = _tx_np(data_np[p0:p1])
                    valid = (u_cols >= 0) & (vals > 0.0)
                    if _np.any(valid):
                        _np.add.at(sums_np, (r_gids[valid], u_cols[valid]), vals[valid])
        elif hasattr(mat, "row") and hasattr(mat, "col") and hasattr(mat, "data"):
            r_arr_raw = _np.asarray(mat.row)
            c_arr_raw = _np.asarray(mat.col)
            d_arr_raw = _np.asarray(mat.data)
            nnz_tot = int(r_arr_raw.shape[0])
            chunk_nnz = 524_288
            for p0 in range(0, nnz_tot, chunk_nnz):
                p1 = min(nnz_tot, p0 + chunk_nnz)
                r_ch = _np.asarray(r_arr_raw[p0:p1], dtype=_np.int64)
                c_ch = _np.asarray(c_arr_raw[p0:p1], dtype=_np.int64)
                vals = _tx_np(d_arr_raw[p0:p1])
                u_cols = col_ug_np[c_ch]
                valid = (r_ch >= 0) & (r_ch < n_cells) & (u_cols >= 0) & (vals > 0.0)
                if _np.any(valid):
                    _np.add.at(sums_np, (cell_gids_np[r_ch[valid]], u_cols[valid]), vals[valid])
        else:
            dense = _np.asarray(mat, dtype=_np.float64)
            if dense.ndim == 1:
                dense = dense[None, :]
            chunk_d = 512
            valid_c = col_ug_np >= 0
            ug_valid = col_ug_np[valid_c]
            same_cols = bool(len(ug_valid) == u_cnt and _np.all(ug_valid == _np.arange(u_cnt)))
            for r0 in range(0, min(n_cells, dense.shape[0]), chunk_d):
                r1 = min(n_cells, dense.shape[0], r0 + chunk_d)
                sub = _tx_np(dense[r0:r1, :])
                for r_loc in range(r1 - r0):
                    gid = cell_gids_py[r0 + r_loc]
                    if same_cols:
                        sums_np[gid] += sub[r_loc]
                    else:
                        sums_np[gid] += _np.bincount(ug_valid, weights=sub[r_loc, valid_c], minlength=u_cnt)
        sums_py = sums_np.tolist()
    else:
        sums_py = [[0.0] * u_cnt for _ in range(k_cnt)]
        if has_indptr:
            indptr_l = [int(x) for x in list(mat.indptr)]
            indices_l = [int(x) for x in list(mat.indices)]
            data_l = [float(x) for x in list(mat.data)]
            is_csc = (fmt_s == "csc") or (fmt_s != "csr" and len(indptr_l) == n_cols + 1 and n_cells != n_cols)
            if is_csc:
                for c_j in range(min(n_cols, len(indptr_l) - 1)):
                    ug = col_to_ugene_py[c_j]
                    if ug < 0:
                        continue
                    for p_k in range(indptr_l[c_j], indptr_l[c_j + 1]):
                        v_f = data_l[p_k]
                        if needs_expm1:
                            cl_v = min(30.0, max(0.0, v_f))
                            v_f = ((float(log_base) ** cl_v) - 1.0) if use_custom_base else math.expm1(cl_v)  # type: ignore[arg-type]
                        if v_f > 0.0:
                            sums_py[cell_gids_py[indices_l[p_k]]][ug] += v_f
            else:
                for r_i in range(min(n_cells, len(indptr_l) - 1)):
                    gid = cell_gids_py[r_i]
                    row_s = sums_py[gid]
                    for p_k in range(indptr_l[r_i], indptr_l[r_i + 1]):
                        ug = col_to_ugene_py[indices_l[p_k]]
                        if ug < 0:
                            continue
                        v_f = data_l[p_k]
                        if needs_expm1:
                            cl_v = min(30.0, max(0.0, v_f))
                            v_f = ((float(log_base) ** cl_v) - 1.0) if use_custom_base else math.expm1(cl_v)  # type: ignore[arg-type]
                        if v_f > 0.0:
                            row_s[ug] += v_f
        elif hasattr(mat, "row") and hasattr(mat, "col") and hasattr(mat, "data"):
            for r_i, c_j, raw_x in zip(mat.row, mat.col, mat.data):
                ug = col_to_ugene_py[int(c_j)]
                if ug < 0:
                    continue
                v_f = float(raw_x)
                if needs_expm1:
                    cl_v = min(30.0, max(0.0, v_f))
                    v_f = ((float(log_base) ** cl_v) - 1.0) if use_custom_base else math.expm1(cl_v)  # type: ignore[arg-type]
                if v_f > 0.0:
                    sums_py[cell_gids_py[int(r_i)]][ug] += v_f
        else:
            rows_src = list(mat)
            if rows_src and not isinstance(rows_src[0], (list, tuple)):
                rows_src = [rows_src]
            for r_i, r_seq in enumerate(rows_src[:n_cells]):
                gid = cell_gids_py[r_i]
                row_s = sums_py[gid]
                for c_j, raw_x in enumerate(r_seq):
                    ug = col_to_ugene_py[c_j]
                    if ug < 0:
                        continue
                    v_f = float(raw_x)
                    if needs_expm1:
                        cl_v = min(30.0, max(0.0, v_f))
                        v_f = ((float(log_base) ** cl_v) - 1.0) if use_custom_base else math.expm1(cl_v)  # type: ignore[arg-type]
                    if v_f > 0.0:
                        row_s[ug] += v_f

    rna_by_group: dict[str, dict[str, float]] = {}
    ago2_by_group: dict[str, float] = {}
    for k_i, grp in enumerate(groups):
        cnt_k = float(max(1, grp_counts[k_i]))
        means_k = [v / cnt_k for v in sums_py[k_i]]
        tot_k = math.fsum(means_k) or 1.0
        scale_k = 1_000_000.0 / tot_k
        tpm_d = {unique_genes[u_i]: means_k[u_i] * scale_k for u_i in range(u_cnt) if means_k[u_i] > 0.0}
        rna_by_group[grp] = tpm_d
        ago2_by_group[grp] = (
            float(tpm_d.get("AGO2", 0.0)) + 0.4 * float(tpm_d.get("AGO1", 0.0)) + 0.3 * float(tpm_d.get("TNRC6A", 0.0))
        )
    return rna_by_group, ago2_by_group, raw_names


class MirageEngine:
    """High-level programmatic interface to MiRAGE v1.25.5 for single-cell, spatial, Snakemake & Nextflow workflows."""

    def __init__(
        self,
        db_path: str | Path | None = None,
        results_root: str | Path | None = None,
        *,
        preset: str | None = None,
        max_cached_jobs: int = 16,
    ) -> None:
        from collections import OrderedDict

        self.db_path = Path(db_path).expanduser().resolve() if db_path else _default_db_path()
        self.default_preset = str(preset).strip() if preset else DEFAULT_CANONICAL_PRESET_ID
        self._owns_tmp = results_root is None
        self._tmp_obj: tempfile.TemporaryDirectory[str] | None = None
        self._explicit_results_root = Path(results_root).expanduser().resolve() if results_root is not None else None
        self._max_cached_jobs = max(1, int(max_cached_jobs))
        self._in_memory_states: OrderedDict[str, dict[str, Any]] = OrderedDict()

    def _remember_in_memory_state(self, job_id: str, state_obj: dict[str, Any]) -> None:
        jid_s = str(job_id)
        self._in_memory_states.pop(jid_s, None)
        self._in_memory_states[jid_s] = state_obj
        while len(self._in_memory_states) > self._max_cached_jobs:
            self._in_memory_states.popitem(last=False)

    def _get_in_memory_state(self, job_id: str) -> dict[str, Any] | None:
        jid_s = str(job_id)
        st = self._in_memory_states.get(jid_s)
        if st is not None:
            self._in_memory_states.move_to_end(jid_s)
        return st

    @property
    def results_root(self) -> Path:
        if self._explicit_results_root is not None:
            return self._explicit_results_root
        if self._tmp_obj is None:
            self._tmp_obj = tempfile.TemporaryDirectory(prefix="mirage_sdk_")
        return Path(self._tmp_obj.name)

    def _ephemeral_or_results_root(self) -> Path:
        if self._explicit_results_root is not None:
            return self._explicit_results_root
        if self._tmp_obj is not None:
            return Path(self._tmp_obj.name)
        return Path(tempfile.gettempdir()) / "mirage_sdk_in_memory"

    def close(self) -> None:
        self._in_memory_states.clear()
        if self._tmp_obj is not None:
            self._tmp_obj.cleanup()
            self._tmp_obj = None

    def __enter__(self) -> "MirageEngine":
        return self

    def __exit__(self, *_exc: Any) -> None:
        self.close()

    @property
    def version(self) -> str:
        return MODEL_VERSION

    @staticmethod
    def _dict_to_csv_text(mapping: dict[str, float], col1: str, col2: str) -> str:
        buf = io.StringIO()
        writer = csv.writer(buf, lineterminator="\n")
        writer.writerow([col1, col2])
        for k, v in sorted(mapping.items()):
            writer.writerow([k, float(v)])
        return buf.getvalue()

    def _build_step1_options(self, preset: str, input_type: str, extra_options: dict[str, Any] | None) -> dict[str, Any]:
        opts = resolve_preset_options(preset)
        opts["presetProfile"] = preset
        eff_it = str((extra_options or {}).get("inputType") or input_type).strip().lower()
        # P1-06, R-06 & G-04: AGO2-IP uses linear post-loading weights; AQ-seq uses 5'-nt MID affinity with linear molar counts (`5nt_linear`).
        if eff_it == "ago2_ip":
            opts["ago2LoadingMode"] = "linear"
        elif eff_it == "aqseq":
            opts["ago2LoadingMode"] = "5nt_linear"
        if extra_options:
            for k_ex, v_ex in extra_options.items():
                if k_ex != "inputType":
                    opts[k_ex] = v_ex
            if eff_it == "aqseq" and "ago2LoadingMode" in extra_options:
                opts["_explicitAgo2LoadingMode"] = True
            if eff_it == "ago2_ip" and "ago2LoadingMode" not in extra_options:
                opts["ago2LoadingMode"] = "linear"
        return opts

    def fit_baseline(
        self,
        *,
        mirna_counts: dict[str, float] | str | os.PathLike[str] | None = None,
        mirna_profile: dict[str, float] | str | os.PathLike[str] | None = None,
        baseline_tpm: dict[str, float] | os.PathLike[str] | Any | None = None,
        baseline_rna: dict[str, float] | os.PathLike[str] | Any | None = None,
        tissue: str = "liver",
        condition: str = "normal",
        input_type: str = "ngs",
        preset: str | None = None,
        extra_options: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Run Step-1 baseline intracellular equilibrium calibration and return the baseline job dictionary."""
        from mirage_core import engine_core as A

        eff_preset = str(preset).strip() if preset else self.default_preset
        eff_mir_src = mirna_counts if mirna_counts is not None else mirna_profile
        if eff_mir_src is None:
            raise ValueError("Provide `mirna_counts` (or alias `mirna_profile`).")
        eff_rna_src = baseline_tpm if baseline_tpm is not None else baseline_rna
        eff_input_type = str((extra_options or {}).get("inputType") or input_type).strip().lower()

        _top_rna_keys = ("baselineInputUnit", "baselineValueColumn", "baselineLengthColumn", "baselineGeneColumn")
        clean_extra = {k: v for k, v in (extra_options or {}).items() if k not in _top_rna_keys} or None
        opts = self._build_step1_options(eff_preset, eff_input_type, clean_extra)
        payload: dict[str, Any] = {
            "tissue": tissue,
            "condition": condition,
            "inputType": eff_input_type,
            "dataUseAcknowledged": True,
            "options": opts,
        }
        if extra_options:
            for rk in _top_rna_keys:
                if extra_options.get(rk) not in (None, ""):
                    payload[rk] = extra_options[rk]
        if self._owns_tmp:
            payload["_skipDiskCsv"] = True
            payload["_inMemoryOnlyState"] = True

        transient_mir_path: Path | None = None
        transient_mir_label: str | None = None
        if isinstance(eff_mir_src, (Path, os.PathLike)):
            p_mir = Path(eff_mir_src).expanduser().resolve()
            if not p_mir.is_file():
                raise FileNotFoundError(f"miRNA input file not found: {p_mir}")
            transient_mir_path = p_mir
            transient_mir_label = p_mir.name
            payload["fileName"] = p_mir.name
        elif isinstance(eff_mir_src, dict) and eff_input_type != "ago2_ip":
            payload["customMirnaCounts"] = eff_mir_src
        elif isinstance(eff_mir_src, dict):
            payload["pastedText"] = self._dict_to_csv_text(eff_mir_src, "miRNA", "expression")
        elif isinstance(eff_mir_src, str):
            payload["pastedText"] = eff_mir_src
        else:
            raise TypeError(f"Unsupported `mirna_counts` type: {type(eff_mir_src).__name__}")

        transient_rna_path: Path | None = None
        transient_rna_label: str | None = None
        if eff_rna_src is not None:
            if hasattr(eff_rna_src, "var_names") and hasattr(eff_rna_src, "X"):
                payload["customBaselineTpm"] = extract_expression_from_anndata(eff_rna_src)
            elif isinstance(eff_rna_src, (Path, os.PathLike)):
                p_rna = Path(eff_rna_src).expanduser().resolve()
                if not p_rna.is_file():
                    raise FileNotFoundError(f"Baseline Control RNA-seq file not found: {p_rna}")
                transient_rna_path = p_rna
                transient_rna_label = p_rna.name
                payload["baselineRnaFileName"] = p_rna.name
            elif isinstance(eff_rna_src, dict):
                payload["customBaselineTpm"] = eff_rna_src
            elif isinstance(eff_rna_src, str):
                payload["baselineRnaText"] = eff_rna_src
            else:
                raise TypeError(f"Unsupported `baseline_rna` type: {type(eff_rna_src).__name__}")

        res = A.run_analysis(
            self.db_path,
            payload,
            self._ephemeral_or_results_root(),
            transient_input_path=transient_mir_path,
            transient_source_label=transient_mir_label,
            transient_baseline_path=transient_rna_path,
            transient_baseline_label=transient_rna_label,
        )
        in_mem_st = res.pop("_inMemoryState", None)
        if isinstance(in_mem_st, dict):
            self._remember_in_memory_state(str(res["jobId"]), in_mem_st)
        return res

    def predict_perturbation(
        self,
        job_id: str | None = None,
        *,
        mirna: str | None = None,
        mirna_profile: dict[str, float] | str | os.PathLike[str] | None = None,
        mirna_counts: dict[str, float] | str | os.PathLike[str] | None = None,
        perturbed_mirna: str | None = None,
        effect: str = "mimic_35pct",
        tissue: str = "liver",
        condition: str = "normal",
        input_type: str = "ngs",
        baseline_rna: dict[str, float] | os.PathLike[str] | Any | None = None,
        baseline_tpm: dict[str, float] | os.PathLike[str] | Any | None = None,
        preset: str | None = None,
        tf_cascade_mode: str = "auto",
        perturb_family: bool = False,
        assay_duration_hours: float | None = None,
        custom_utr_sequences: list[dict[str, Any]] | str | None = None,
        post_perturbation_ago2_ip: dict[str, Any] | None = None,
        evaluate_dose_stability: bool = False,
        extra_options: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Run perturbation either on an existing `job_id` or in one shot from `mirna_profile` (`Ext-2` unified)."""
        from mirage_core import engine_core as A

        eff_preset = str(preset).strip() if preset else self.default_preset
        eff_mir = mirna or perturbed_mirna
        if not eff_mir:
            raise ValueError("Specify `mirna` (or `perturbed_mirna`).")
        eff_prof = mirna_profile if mirna_profile is not None else mirna_counts
        eff_base_rna = baseline_rna if baseline_rna is not None else baseline_tpm
        merged_extra = dict(extra_options) if extra_options else {}
        if assay_duration_hours is not None:
            merged_extra["assayDurationHours"] = assay_duration_hours
        if custom_utr_sequences is not None and "utrSequences" not in merged_extra:
            merged_extra["utrSequences"] = custom_utr_sequences
        if post_perturbation_ago2_ip is not None and "postPerturbationAgo2Ip" not in merged_extra:
            merged_extra["postPerturbationAgo2Ip"] = post_perturbation_ago2_ip
        if evaluate_dose_stability and "evaluateDoseStability" not in merged_extra:
            merged_extra["evaluateDoseStability"] = True

        def _build_step2_payload(jid: str) -> dict[str, Any]:
            req: dict[str, Any] = {
                "jobId": jid,
                "mirna": eff_mir,
                "effect": effect,
                "tfCascadeMode": tf_cascade_mode,
                "perturbFamily": bool(perturb_family),
                "evaluateDoseStability": False,
            }
            if self._owns_tmp:
                req["_skipDiskCsv"] = True
            st_mem = self._get_in_memory_state(jid)
            if st_mem is not None:
                req["_inMemoryState"] = st_mem
            for k_opt, v_opt in merged_extra.items():
                if k_opt != "jobId":
                    req[k_opt] = v_opt
            return req

        if job_id is not None:
            return A.run_option_mirna_perturbation(
                self.db_path,
                _build_step2_payload(job_id),
                self._ephemeral_or_results_root(),
            )
        if eff_prof is None:
            raise ValueError("Provide either `job_id` or `mirna_profile` (alias `mirna_counts`).")

        # Strip Step-2-only execution flags when building Step-1 baseline options
        step1_extra = {
            k: v
            for k, v in merged_extra.items()
            if k
            not in {
                "evaluateDoseStability",
                "pointPredictionOnly",
                "writeDataBCsv",
                "_returnInMemoryRows",
                "returnInMemoryRows",
                "perturbFamily",
                "assayDurationHours",
                "locusId",
                "locusShare",
                "locusShareMode",
                "postPerturbationAgo2Ip",
                "measuredPostAgo2Ip",
                "tfCascadeControl",
                "maskedTfDrivers",
            }
        }
        base_res = self.fit_baseline(
            mirna_counts=eff_prof,
            baseline_tpm=eff_base_rna,
            tissue=tissue,
            condition=condition,
            input_type=input_type,
            preset=eff_preset,
            extra_options=step1_extra or None,
        )
        return A.run_option_mirna_perturbation(
            self.db_path,
            _build_step2_payload(base_res["jobId"]),
            self._ephemeral_or_results_root(),
        )

    def solve_equilibrium(
        self,
        mirna_profile: dict[str, float] | str,
        baseline_rna: dict[str, float] | str | None = None,
        *,
        tissue: str = "liver",
        condition: str = "normal",
        input_type: str = "ngs",
        preset: str = DEFAULT_CANONICAL_PRESET_ID,
        extra_options: dict[str, Any] | None = None,
    ) -> Any:
        """Decoupled Stage 1: solve baseline AGO2-RISC equilibrium in memory (`Ext-11`)."""
        from mirage_core.pipeline import solve_equilibrium as _solve_eq

        return _solve_eq(
            self.db_path,
            mirna_profile,
            baseline_rna=baseline_rna,
            tissue=tissue,
            condition=condition,
            input_type=input_type,
            preset=preset,
            extra_options=extra_options,
            results_root=self.results_root,
        )

    @staticmethod
    def estimate_effects(workspace: Any, **kwargs: Any) -> dict[str, Any]:
        """Decoupled Stage 2: estimate perturbation effects in memory without writing CSVs (`Ext-11`)."""
        from mirage_core.pipeline import estimate_effects as _est_eff

        return _est_eff(workspace, **kwargs)

    @staticmethod
    def classify_candidates(effects_result: dict[str, Any], **kwargs: Any) -> dict[str, Any]:
        """Decoupled Stage 3: classify candidate genes & blinded 3-way triage from in-memory rows (`Ext-11`)."""
        from mirage_core.pipeline import classify_candidates as _cls_cand

        return _cls_cand(effects_result, **kwargs)

    @staticmethod
    def export_files(effects_result: dict[str, Any], out_dir: str | Path) -> dict[str, str]:
        """Decoupled Stage 4: explicitly export CSV/JSON artifacts to disk (`Ext-11`)."""
        from mirage_core.pipeline import export_files as _exp_files

        return _exp_files(effects_result, out_dir)

    def predict_anndata_by_group(
        self,
        adata_rna: Any,
        *,
        mirna_by_group: dict[str, dict[str, float]] | dict[str, float] | str = "auto_lineage_atlas",
        mirna_profiles_by_group: dict[str, dict[str, float]] | dict[str, float] | str | None = None,
        mirna_counts: dict[str, dict[str, float]] | dict[str, float] | str | None = None,
        perturbed_mirna: str | None = None,
        mirna: str | None = None,
        effect: str = "mimic_35pct",
        groupby: str = "cell_type",
        raw_counts_layer: str | None = None,
        gene_symbol_col: str | None = None,
        tissue: str = "liver",
        condition: str = "normal",
        preset: str | None = None,
        tf_cascade_mode: str = "auto",
        strict_linear: bool = False,
        scale_stoichiometry_by_ago2_mrna: bool = False,
        point_prediction_only: bool = True,
    ) -> dict[str, Any]:
        """Compute Cell-State-Dependent miRNA Target Rewiring across single-cell / spatial clusters (`P4-04`, `E-05`, `D-04`).

        Solves the coupled intracellular AGO2 competition field independently for each cell state `g in adata_rna.obs[groupby]`,
        supporting `mirna_by_group="auto_lineage_atlas"` (`CELL_LINEAGE_SMALL_RNA_ATLAS`, or alias `mirna_counts="auto_lineage"`)
        and optional `AGO2/TNRC6`-scaled stoichiometry across cell states.
        """
        preset = str(preset).strip() if preset else self.default_preset
        if mirna_profiles_by_group is not None:
            mirna_by_group = mirna_profiles_by_group
        elif mirna_counts is not None:
            mirna_by_group = mirna_counts
        if not perturbed_mirna and mirna:
            perturbed_mirna = mirna
        if not perturbed_mirna:
            raise ValueError("Specify perturbed_mirna (or alias mirna) for predict_anndata_by_group.")
        groups = sorted({str(v) for v in adata_rna.obs[groupby]})
        if not groups:
            raise ValueError(f"No groups found in adata_rna.obs[{groupby!r}].")

        use_auto_atlas = isinstance(mirna_by_group, str) and mirna_by_group.strip().lower() in {
            "auto",
            "auto_lineage_atlas",
            "lineage_atlas",
        }
        if isinstance(mirna_by_group, str) and not use_auto_atlas:
            raise ValueError(f"Unsupported mirna_by_group mode {mirna_by_group!r}; use a dict or 'auto_lineage_atlas'.")
        first_val = next(iter(mirna_by_group.values())) if (isinstance(mirna_by_group, dict) and mirna_by_group) else None
        is_nested_mir = isinstance(first_val, dict)

        # Single-pass O(nnz) cluster aggregation across CSR/CSC/COO/Dense/Pure-Python (`P2-4`)
        rna_by_grp, ago2_score_by_grp, var_names = extract_expression_from_anndata_grouped(
            adata_rna,
            groupby=groupby,
            layer=raw_counts_layer,
            gene_symbol_col=gene_symbol_col,
            strict_linear=strict_linear,
        )
        lfc_rows_py: list[list[float]] = [[0.0] * len(var_names) for _ in range(len(groups))]
        by_group_results: dict[str, dict[str, Any]] = {}
        # Store ONLY genuinely expressed (`dataA_tpm >= 1.0`) predictions in `expressed_lfc_by_gene_group`
        # so unexpressed dropout genes are NEVER zero-imputed as fake cell-state rewiring (`Reviewer B`)!
        expressed_lfc_by_gene_group: dict[str, dict[str, float]] = {}
        expressed_tpm_by_gene_group: dict[str, dict[str, float]] = {}

        from mirage_core.presets import resolve_preset_options
        from mirage_core.sc_rewiring import compute_empirical_bayes_ago2_stoichiometry

        preset_base_opts = resolve_preset_options(preset)
        base_rho = float(preset_base_opts.get("stoichiometryRatio", V1_23_CALIBRATED_PRESET.get("stoichiometryRatio", 0.048)))
        eb_rho_by_grp = (
            compute_empirical_bayes_ago2_stoichiometry(rna_by_grp, base_stoichiometry_ratio=base_rho)
            if scale_stoichiometry_by_ago2_mrna
            else {}
        )
        _ = ago2_score_by_grp

        prev_cluster_f_free: dict[str, float] | None = None
        for gi, grp in enumerate(groups):
            rna_tpm = rna_by_grp[grp]
            if use_auto_atlas:
                mir_prof = resolve_lineage_mirna_profile(grp)
            elif is_nested_mir:
                assert isinstance(mirna_by_group, dict)
                mir_prof = dict(mirna_by_group[grp])  # type: ignore[arg-type]
            else:
                assert isinstance(mirna_by_group, dict)
                mir_prof = dict(mirna_by_group)  # type: ignore[arg-type]
            extra_opts_g: dict[str, Any] = {}
            if scale_stoichiometry_by_ago2_mrna and grp in eb_rho_by_grp:
                extra_opts_g["stoichiometryRatio"] = eb_rho_by_grp[grp]
            if point_prediction_only:
                extra_opts_g["pointPredictionOnly"] = True
            if prev_cluster_f_free is not None:
                extra_opts_g["_initialFFreeByGuide"] = prev_cluster_f_free
            extra_opts_g["_skipDiskCsv"] = True
            extra_opts_g["_returnInMemoryRows"] = True
            res_g = self.predict_perturbation(
                mirna_profile=mir_prof,
                perturbed_mirna=perturbed_mirna,
                effect=effect,
                tissue=tissue,
                condition=condition,
                baseline_rna=rna_tpm,
                preset=preset,
                tf_cascade_mode=tf_cascade_mode,
                extra_options=extra_opts_g,
            )
            st_g_mem = self._get_in_memory_state(str(res_g.get("jobId") or ""))
            if isinstance(st_g_mem, dict):
                eq_g_mem = st_g_mem.get("perGuideEquilibriumDataA")
                if isinstance(eq_g_mem, dict) and eq_g_mem:
                    prev_cluster_f_free = {
                        str(mk): float(vk.get("freeAgo2PerMrna", 0.0))
                        for mk, vk in eq_g_mem.items()
                        if isinstance(vk, dict) and float(vk.get("freeAgo2PerMrna", 0.0)) > 0.0
                    } or prev_cluster_f_free
            gene_lfc_g: dict[str, float] = {}
            if isinstance(res_g.get("inMemoryDataBRows"), list):
                for row in res_g["inMemoryDataBRows"]:
                    gs = str(row.get("Gene_Symbol") or "").strip().upper()
                    tpm_a = float(row.get("dataA_tpm") or 0.0)
                    if gs and tpm_a > 0.0:
                        cal_v = row.get("calibrated_log2_fold_change")
                        v_f = float(cal_v if cal_v not in (None, "") else row["log2_fold_change"])
                        gene_lfc_g[gs] = v_f
                        if tpm_a >= 1.0:
                            expressed_lfc_by_gene_group.setdefault(gs, {})[grp] = v_f
                            expressed_tpm_by_gene_group.setdefault(gs, {})[grp] = tpm_a
            else:
                job_dir = self.results_root / str(res_g.get("jobId") or "")
                data_b_file = job_dir / Path(str((res_g.get("files") or {}).get("dataB") or "")).name
                if data_b_file.is_file():
                    with data_b_file.open("r", encoding="utf-8") as fh:
                        for row in csv.DictReader(fh):
                            gs = str(row.get("Gene_Symbol") or "").strip().upper()
                            tpm_a = float(row.get("dataA_tpm") or 0.0)
                            if gs and tpm_a > 0.0:
                                cal_v = row.get("calibrated_log2_fold_change")
                                v_f = float(cal_v if cal_v not in (None, "") else row["log2_fold_change"])
                                gene_lfc_g[gs] = v_f
                                if tpm_a >= 1.0:
                                    expressed_lfc_by_gene_group.setdefault(gs, {})[grp] = v_f
                                    expressed_tpm_by_gene_group.setdefault(gs, {})[grp] = tpm_a

            for vj, v_sym in enumerate(var_names):
                val_gv = gene_lfc_g.get(str(v_sym).strip().upper(), 0.0)
                lfc_rows_py[gi][vj] = val_gv
            by_group_results[grp] = {
                "summary": res_g.get("summary"),
                "geneLog2FC": gene_lfc_g,
                "effectiveStoichiometryRatio": eb_rho_by_grp.get(grp, base_rho),
                "topChanges": (res_g.get("topChanges") or [])[:20],
            }

        # Identify genuine Cell-State Rewired Genes ONLY across co-expressed groups (`>= 2` expressed states),
        # cleanly separating unilateral/dropout expression into `lineageRestrictedGenes` (`Reviewer B`)!
        thr_15 = math.log2(1.5)
        rewired_genes: list[dict[str, Any]] = []
        lineage_restricted_genes: list[dict[str, Any]] = []
        for g_sym, g_map in expressed_lfc_by_gene_group.items():
            if len(g_map) < 2:
                only_grp, only_lfc = next(iter(g_map.items()))
                lineage_restricted_genes.append(
                    {
                        "geneSymbol": g_sym,
                        "expressedGroup": only_grp,
                        "predictedLog2FCInExpressedGroup": round(only_lfc, 5),
                        "baselineTpm": round(expressed_tpm_by_gene_group[g_sym][only_grp], 3),
                        "classification": "lineage_restricted_expression",
                    }
                )
                continue
            vals = list(g_map.values())
            lo_v, hi_v = min(vals), max(vals)
            spread = hi_v - lo_v
            sign_flip = (lo_v <= -0.10 and hi_v >= 0.10)
            cand_flip = (any(abs(v) >= thr_15 for v in vals) and any(abs(v) < 0.5 * thr_15 for v in vals))
            if spread >= 0.25 or sign_flip or cand_flip:
                rewired_genes.append(
                    {
                        "geneSymbol": g_sym,
                        "expressedGroupCount": len(g_map),
                        "log2FCByGroup": {k: round(v, 5) for k, v in sorted(g_map.items())},
                        "interCellStateSpreadLog2FC": round(spread, 5),
                        "signFlipAcrossCellStates": sign_flip,
                        "candidate1_5xFlipAcrossCellStates": cand_flip,
                    }
                )
        rewired_genes.sort(key=lambda r: (-int(r["signFlipAcrossCellStates"]), -float(r["interCellStateSpreadLog2FC"]), r["geneSymbol"]))
        lineage_restricted_genes.sort(key=lambda r: (-abs(float(r["predictedLog2FCInExpressedGroup"])), r["geneSymbol"]))
        lfc_mat_out: Any = _np.asarray(lfc_rows_py, dtype=_np.float64) if _np is not None else lfc_rows_py

        return {
            "modelVersion": MODEL_VERSION,
            "groupby": groupby,
            "groups": groups,
            "perturbedMirna": perturbed_mirna,
            "effect": effect,
            "mirnaEvidenceTier": "lineage_atlas_prior" if use_auto_atlas else "user_supplied_mirna_profile",
            "groupPredictions": by_group_results,
            "groupByVarLog2FCMatrix": lfc_mat_out,
            "varNames": var_names,
            "cellStateRewiredGenes": rewired_genes[:100],
            "lineageRestrictedGenes": lineage_restricted_genes[:100],
        }

    def compare_cell_states(self, **kwargs: Any) -> dict[str, Any]:
        """Run Exact `2^3 = 8` Shapley Competition Rewiring Decomposition between two cell states (`Proposal B`)."""
        from mirage_core.sc_rewiring import compare_cell_states as _cmp_states

        return _cmp_states(self.db_path, **kwargs)

    @staticmethod
    def render_cell_state_rewiring_svg(scrd_result: dict[str, Any]) -> str:
        """Render CSP-strict Ternary Attribution SVG for `compare_cell_states` output."""
        from mirage_core.sc_rewiring import render_cell_state_rewiring_svg as _render_svg

        return _render_svg(scrd_result)

    def reverse_deconvolve(
        self,
        *,
        mirna_profile: dict[str, float] | str,
        effect_table_text: str | None = None,
        observed_lfc: dict[str, float] | None = None,
        tissue: str = "liver",
        condition: str = "normal",
        preset: str | None = None,
        perturbation_scope: str = "acute_single_perturbation",
        extra_payload: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Run Reverse MiRAGE simultaneous FWL + full-rank eigen-subspace multi-family deconvolution."""
        from mirage_core import engine_core as A

        if effect_table_text is None:
            if not isinstance(observed_lfc, dict) or not observed_lfc:
                raise ValueError("Provide either `effect_table_text` or `observed_lfc` dict.")
            effect_table_text = self._dict_to_csv_text(observed_lfc, "Gene_Symbol", "log2FC")
        base_res = self.fit_baseline(mirna_counts=mirna_profile, tissue=tissue, condition=condition, preset=preset)
        jid_r = str(base_res["jobId"])
        req: dict[str, Any] = {
            "jobId": jid_r,
            "reverseInputMode": "effect_table",
            "effectTableText": effect_table_text,
            "perturbationScope": perturbation_scope,
        }
        st_r = self._get_in_memory_state(jid_r)
        if st_r is not None:
            req["_inMemoryState"] = st_r
        if self._owns_tmp:
            req["_skipDiskCsv"] = True
        if extra_payload:
            req.update(extra_payload)
        return A.run_option_reverse_mirage(self.db_path, req, self.results_root)

    deconvolve_reverse = reverse_deconvolve

    def predict_5p_isomir_shift(
        self,
        *,
        mirna_profile: dict[str, float] | str,
        mirna: str,
        shift_5p: int = -1,
        variant_fraction: float = 0.5,
        isomir_sequence: str | None = None,
        tissue: str = "liver",
        condition: str = "normal",
        baseline_rna: dict[str, float] | Any | None = None,
        preset: str | None = None,
    ) -> dict[str, Any]:
        """Run 5'-isomiR cleavage-shift (+/-1..3 nt) network rewiring under precursor mass conservation."""
        from mirage_core import engine_core as A

        sh_i = int(shift_5p)
        if sh_i == 0 or abs(sh_i) > 3:
            raise ValueError("shift_5p must be a non-zero integer in {-3, -2, -1, +1, +2, +3}.")
        pct_a = max(1, min(100, int(round(float(variant_fraction) * 100.0 if float(variant_fraction) <= 1.0 else float(variant_fraction)))))
        base_res = self.fit_baseline(
            mirna_counts=mirna_profile,
            baseline_tpm=baseline_rna,
            tissue=tissue,
            condition=condition,
            preset=preset,
        )
        jid_i = str(base_res["jobId"])
        canon_m = str(mirna).strip()
        wt_seq = ""
        if self.db_path.is_file():
            conn = sqlite3.connect(f"file:{self.db_path}?mode=ro", uri=True)
            try:
                canon_m = A.canonical_from_payload(conn, canon_m)
                r_s = conn.execute("SELECT sequence FROM mirna_catalog WHERE canonical_name = ?", (canon_m,)).fetchone()
                if r_s and r_s[0]:
                    wt_seq = str(r_s[0]).strip().upper().replace("T", "U")
            finally:
                conn.close()
        eff_iso_seq = str(isomir_sequence or "").strip().upper().replace("T", "U")
        if not eff_iso_seq:
            if not wt_seq:
                raise ValueError(f"Cannot derive shifted 5'-isomiR sequence for {canon_m!r}; supply `isomir_sequence`.")
            eff_iso_seq = ("U" * (-sh_i) + wt_seq[: len(wt_seq) + sh_i]) if sh_i < 0 else (wt_seq[sh_i:] + "U" * sh_i)
        req_iso: dict[str, Any] = {
            "jobId": jid_i,
            "originalMirna": canon_m,
            "isomirA": f"{canon_m}|{sh_i:+d}",
            "isomirASequence": eff_iso_seq,
            "percentA": pct_a,
        }
        st_i = self._get_in_memory_state(jid_i)
        if st_i is not None:
            req_iso["_inMemoryState"] = st_i
        return A.run_option_isomir(self.db_path, req_iso, self.results_root)

    def predict_isomir(
        self,
        *,
        mirna_profile: dict[str, float] | str,
        original_mirna: str,
        isomir_a: str,
        percent_a: int = 50,
        isomir_b: str = "",
        tissue: str = "liver",
        condition: str = "normal",
        baseline_rna: dict[str, float] | Any | None = None,
        preset: str = DEFAULT_CANONICAL_PRESET_ID,
    ) -> dict[str, Any]:
        """Run 5'-isomiR cleavage-shift network rewiring under precursor mass conservation (`P4-04`)."""
        from mirage_core import engine_core as A

        base_res = self.fit_baseline(
            mirna_counts=mirna_profile,
            baseline_tpm=baseline_rna,
            tissue=tissue,
            condition=condition,
            preset=preset,
        )
        jid_i = str(base_res["jobId"])
        req_iso: dict[str, Any] = {
            "jobId": jid_i,
            "originalMirna": original_mirna,
            "isomirA": isomir_a,
            "isomirB": isomir_b,
            "percentA": int(percent_a),
        }
        st_i = self._get_in_memory_state(jid_i)
        if st_i is not None:
            req_iso["_inMemoryState"] = st_i
        return A.run_option_isomir(
            self.db_path,
            req_iso,
            self.results_root,
        )

    def dose_response(
        self,
        *,
        mirna_profile: dict[str, float] | str,
        mirna: str,
        modality: str = "mimic",
        tissue: str = "liver",
        condition: str = "normal",
        baseline_rna: dict[str, float] | Any | None = None,
        empirical_calibration_series: list[dict[str, Any]] | None = None,
        empirical_dose_series: list[dict[str, Any]] | None = None,
    ) -> dict[str, Any]:
        """Run multi-dose mimic/antagomir specificity sweet-spot & NLME calibration curve analysis (`P4-04`, `E-05`)."""
        from mirage_core import engine_core as A

        base_res = self.fit_baseline(mirna_counts=mirna_profile, baseline_tpm=baseline_rna, tissue=tissue, condition=condition)
        jid_d = str(base_res["jobId"])
        req: dict[str, Any] = {"jobId": jid_d, "mirna": mirna, "modality": modality}
        st_d = self._get_in_memory_state(jid_d)
        if st_d is not None:
            req["_inMemoryState"] = st_d
        if self._owns_tmp:
            req["_skipDiskCsv"] = True
        eff_series = empirical_dose_series if empirical_dose_series is not None else empirical_calibration_series
        if eff_series is not None:
            req["empiricalDoseSeries"] = eff_series
        return A.run_option_mimic_dose_response(self.db_path, req, self._ephemeral_or_results_root())

    @staticmethod
    def calibrate_dose(
        calibration_series: list[dict[str, Any]],
        model_curve: list[dict[str, Any]],
        *,
        baseline_endogenous_share_pct: float = 0.0,
    ) -> dict[str, Any]:
        from mirage_core import engine_core as A

        return A.evaluate_multistage_dose_calibration_series(
            calibration_series,
            model_curve,
            baseline_endogenous_share_pct=baseline_endogenous_share_pct,
        )

    @staticmethod
    def verify_mediation(**kwargs: Any) -> dict[str, Any]:
        """Run 4-arm batch-orthogonal HC2 CRISPR causal mediation verification (`P4-04`)."""
        from mirage_core import engine_core as A

        return A.verify_specific_mediation_pathway(**kwargs)

    def stoichiometry_sensitivity(
        self,
        *,
        mirna_profile: dict[str, float] | str,
        mirna: str,
        effect: str = "mimic_35pct",
        tissue: str = "liver",
        condition: str = "normal",
        baseline_rna: dict[str, float] | Any | None = None,
    ) -> dict[str, Any]:
        """Run intracellular AGO2:mRNA stoichiometry ratio (`rho`) phase-space sensitivity sweep (`P4-04`)."""
        from mirage_core import engine_core as A

        base_res = self.fit_baseline(mirna_counts=mirna_profile, baseline_tpm=baseline_rna, tissue=tissue, condition=condition)
        jid_s = str(base_res["jobId"])
        req_s: dict[str, Any] = {"jobId": jid_s, "mirna": mirna, "effect": effect}
        st_s = self._get_in_memory_state(jid_s)
        if st_s is not None:
            req_s["_inMemoryState"] = st_s
        return A.run_option_stoichiometry_sensitivity(
            self.db_path,
            req_s,
            self.results_root,
        )

    def protocol_card(self, **kwargs: Any) -> dict[str, Any]:
        """Generate a sequence-grounded Wet-Lab Prospective Protocol Card, auto-enriching DB coordinates & guide sequence."""
        mir = str(kwargs.get("perturbed_mirna") or "").strip()
        gene = str(kwargs.get("target_gene") or "").strip().upper()
        if self.db_path.is_file() and mir:
            conn = sqlite3.connect(f"file:{self.db_path}?mode=ro", uri=True)
            try:
                if not kwargs.get("guide_sequence"):
                    r_seq = conn.execute("SELECT sequence FROM mirna_catalog WHERE canonical_name = ?", (mir,)).fetchone()
                    if r_seq and r_seq[0]:
                        kwargs["guide_sequence"] = str(r_seq[0])
                if (not gene or gene == "PRIMARY_TARGET"):
                    r_top = conn.execute(
                        """
                        SELECT tp.gene_symbol
                        FROM target_prediction tp
                        JOIN targetscan_family_member fm ON fm.targetscan_family = tp.targetscan_family
                        WHERE fm.canonical_name = ?
                        ORDER BY tp.weighted_context_score ASC, tp.gene_symbol ASC
                        LIMIT 1
                        """,
                        (mir,),
                    ).fetchone()
                    if r_top and r_top[0]:
                        gene = str(r_top[0]).upper()
                        kwargs["target_gene"] = gene
                if gene and not kwargs.get("site_records"):
                    s_rows = conn.execute(
                        """
                        SELECT transcript_id, utr_start, utr_end, site_type
                        FROM target_guide_binding_site
                        WHERE canonical_name = ? AND gene_symbol = ?
                        ORDER BY context_score ASC, utr_start ASC
                        LIMIT 4
                        """,
                        (mir, gene),
                    ).fetchall()
                    if not s_rows:
                        s_rows = conn.execute(
                            """
                            SELECT tbs.transcript_id, tbs.utr_start, tbs.utr_end, tbs.site_type
                            FROM target_binding_site tbs
                            JOIN targetscan_family_member fm ON fm.targetscan_family = tbs.targetscan_family
                            WHERE fm.canonical_name = ? AND tbs.gene_symbol = ?
                            ORDER BY tbs.context_score ASC, tbs.utr_start ASC
                            LIMIT 4
                            """,
                            (mir, gene),
                        ).fetchall()
                    if s_rows:
                        kwargs["site_records"] = [
                            {"transcriptId": str(r[0] or ""), "utrStart": int(r[1] or 0), "utrEnd": int(r[2] or 0), "siteType": str(r[3] or "8mer")}
                            for r in s_rows
                        ]
                if not kwargs.get("flanking_utr_sequence") and gene:
                    from mirage_core.atlas_sidecar import get_biophysical_sidecar_atlas

                    sc_a = get_biophysical_sidecar_atlas()
                    utr_s = (getattr(sc_a, "gene_utr_sequences", None) or {}).get(gene)
                    if utr_s:
                        kwargs["flanking_utr_sequence"] = utr_s
                    elif gene.startswith("DEMO_") and kwargs.get("guide_sequence"):
                        g_u = "".join(
                            ch
                            for ch in str(kwargs["guide_sequence"]).upper().replace("T", "U")
                            if ch in {"A", "U", "G", "C"}
                        )
                        if len(g_u) >= 8:
                            wc = {"A": "T", "U": "A", "G": "C", "C": "G"}
                            mre_dna = "".join(wc[b] for b in reversed(g_u[1:8])) + "A"
                            kwargs["flanking_utr_sequence"] = (
                                "ACGTACGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGGC"
                                + mre_dna
                                + "TGGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAGCTGATCGATCGATCGTAGCTAGCTAG"
                            )
                if not kwargs.get("endogenous_human_seeds"):
                    all_seq_rows = conn.execute(
                        "SELECT sequence FROM mirna_catalog WHERE sequence IS NOT NULL AND length(sequence) >= 8"
                    ).fetchall()
                    kwargs["endogenous_human_seeds"] = {
                        str(r[0]).upper().replace("T", "U")[1:8] for r in all_seq_rows if r[0]
                    }
            finally:
                conn.close()
        return build_wetlab_protocol_card(**kwargs)

    @staticmethod
    def list_showcases() -> tuple[dict[str, Any], ...]:
        return SIGNATURE_DISCOVERY_SHOWCASES
