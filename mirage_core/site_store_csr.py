"""Compiler-free CSR memory-mapped (`mmap`) reference binding-site store (`P0-5`, `P2-4`).

Replaces unsafe `/tmp/*.pkl` (`pickle.load` RCE risk + `284.3 MB` duplicated Python tuple heap per worker)
with zero-pickle, OS-page-shared `np.load(..., mmap_mode='r', allow_pickle=False)` CSR tables stored inside
a user-owned `0700` cache directory (`get_secure_user_cache_dir`).

Exposes drop-in `collections.abc.Mapping` and `collections.abc.Sequence` views (`by_family`, `by_family_gene`,
`by_gene_family`, `by_guide`, `by_guide_gene`, `by_gene_guide`) so every solver, uncertainty-bound, and audit
consumer works transparently with zero C/Cython compilation required.
"""
from __future__ import annotations

from collections.abc import Iterator, Mapping, Sequence
import json
import math
import os
from pathlib import Path
import shutil
import stat
import sys
from typing import Any

from mirage_core.io_sqlite import get_secure_user_cache_dir

try:
    import numpy as np  # type: ignore

    HAS_NUMPY = True
except ImportError:  # pragma: no cover
    np = None  # type: ignore
    HAS_NUMPY = False

CSR_STORE_FORMAT_VERSION = 2

SiteRecordTuple = tuple[str, str, int, int, str, float, float, float, float, float | None]


class _CsrTableBacking:
    """Contiguous memory-mapped CSR backing for one binding-site table (`target_binding_site` or `target_guide_binding_site`)."""

    __slots__ = (
        "owners",
        "owner_to_id",
        "genes",
        "gene_to_id",
        "txs",
        "stypes",
        "owner_indptr",
        "owner_pair_indptr",
        "pair_owner_ids",
        "pair_gene_ids",
        "pair_indptr",
        "gene_id_arr",
        "tx_id_arr",
        "us_arr",
        "ue_arr",
        "stype_id_arr",
        "floats_arr",
        "gene_rev_indptr",
        "gene_rev_row_idx",
        "gene_rev_owner_id",
    )

    def __init__(
        self,
        *,
        owners: tuple[str, ...],
        genes: tuple[str, ...],
        txs: tuple[str, ...],
        stypes: tuple[str, ...],
        owner_indptr: Any,
        owner_pair_indptr: Any,
        pair_owner_ids: Any,
        pair_gene_ids: Any,
        pair_indptr: Any,
        gene_id_arr: Any,
        tx_id_arr: Any,
        us_arr: Any,
        ue_arr: Any,
        stype_id_arr: Any,
        floats_arr: Any,
        gene_rev_indptr: Any,
        gene_rev_row_idx: Any,
        gene_rev_owner_id: Any,
    ) -> None:
        intern = sys.intern
        self.owners = tuple(intern(s) for s in owners)
        self.owner_to_id = {s: i for i, s in enumerate(self.owners)}
        self.genes = tuple(intern(s) for s in genes)
        self.gene_to_id = {s: i for i, s in enumerate(self.genes)}
        self.txs = tuple(intern(s) for s in txs)
        self.stypes = tuple(intern(s) for s in stypes)
        self.owner_indptr = owner_indptr
        self.owner_pair_indptr = owner_pair_indptr
        self.pair_owner_ids = pair_owner_ids
        self.pair_gene_ids = pair_gene_ids
        self.pair_indptr = pair_indptr
        self.gene_id_arr = gene_id_arr
        self.tx_id_arr = tx_id_arr
        self.us_arr = us_arr
        self.ue_arr = ue_arr
        self.stype_id_arr = stype_id_arr
        self.floats_arr = floats_arr
        self.gene_rev_indptr = gene_rev_indptr
        self.gene_rev_row_idx = gene_rev_row_idx
        self.gene_rev_owner_id = gene_rev_owner_id

    def decode_row(self, row_i: int) -> SiteRecordTuple:
        fl = self.floats_arr[row_i]
        rk = float(fl[4])
        return (
            self.genes[int(self.gene_id_arr[row_i])],
            self.txs[int(self.tx_id_arr[row_i])],
            int(self.us_arr[row_i]),
            int(self.ue_arr[row_i]),
            self.stypes[int(self.stype_id_arr[row_i])],
            float(fl[0]),
            float(fl[1]),
            float(fl[2]),
            float(fl[3]),
            (None if math.isnan(rk) else rk),
        )

    def decode_slice(self, lo: int, hi: int) -> list[SiteRecordTuple]:
        if hi <= lo:
            return []
        genes = self.genes
        txs = self.txs
        stypes = self.stypes
        g_ids = self.gene_id_arr[lo:hi].tolist()
        t_ids = self.tx_id_arr[lo:hi].tolist()
        us_l = self.us_arr[lo:hi].tolist()
        ue_l = self.ue_arr[lo:hi].tolist()
        st_l = self.stype_id_arr[lo:hi].tolist()
        fl_l = self.floats_arr[lo:hi].tolist()
        isnan = math.isnan
        return [
            (
                genes[g_ids[k]],
                txs[t_ids[k]],
                us_l[k],
                ue_l[k],
                stypes[st_l[k]],
                fl_l[k][0],
                fl_l[k][1],
                fl_l[k][2],
                fl_l[k][3],
                (None if isnan(fl_l[k][4]) else fl_l[k][4]),
            )
            for k in range(hi - lo)
        ]

    def build_expressed_gene_mask(self, g2i: dict[str, int], m_conc_list: list[float]) -> Any:
        """Vectorized boolean mask of shape `(len(self.genes),)` built ONCE per simulation (`E1`)."""
        if not HAS_NUMPY or np is None:
            return None
        return np.fromiter(
            ((g in g2i and m_conc_list[g2i[g]] > 0.0) for g in self.genes),
            dtype=bool,
            count=len(self.genes),
        )

    def build_gene_sim_index_map(self, g2i: dict[str, int], m_conc_list: list[float]) -> Any:
        """Vectorized `int32` mapping `csr_gene_id -> simulation gi` (`-1` when unexpressed; `R-11`)."""
        if not HAS_NUMPY or np is None:
            return None
        return np.fromiter(
            ((g2i[g] if (g in g2i and m_conc_list[g2i[g]] > 0.0) else -1) for g in self.genes),
            dtype=np.int32,
            count=len(self.genes),
        )

    def extract_expressed_slice_arrays(self, lo: int, hi: int, gene_sim_idx: Any) -> dict[str, Any] | None:
        """Zero-tuple NumPy slice extraction returning flat columnar arrays for expressed genes (`R-11`)."""
        if hi <= lo or gene_sim_idx is None or not HAS_NUMPY or np is None:
            return None
        g_slice = self.gene_id_arr[lo:hi]
        sim_gi = gene_sim_idx[g_slice]
        keep_rel = np.flatnonzero(sim_gi >= 0)
        if keep_rel.size == 0:
            return {
                "size": 0,
                "sim_gi": sim_gi[:0],
                "csr_gid": g_slice[:0],
                "tx_id": self.tx_id_arr[:0],
                "us": self.us_arr[:0],
                "ue": self.ue_arr[:0],
                "stype_id": self.stype_id_arr[:0],
                "floats": self.floats_arr[:0],
                "genes_vocab": self.genes,
                "txs_vocab": self.txs,
                "stypes_vocab": self.stypes,
            }
        idx = lo + keep_rel
        return {
            "size": int(keep_rel.size),
            "sim_gi": sim_gi[keep_rel],
            "csr_gid": self.gene_id_arr[idx],
            "tx_id": self.tx_id_arr[idx],
            "us": self.us_arr[idx],
            "ue": self.ue_arr[idx],
            "stype_id": self.stype_id_arr[idx],
            "floats": self.floats_arr[idx],
            "genes_vocab": self.genes,
            "txs_vocab": self.txs,
            "stypes_vocab": self.stypes,
        }

    def extract_expressed_index_arrays(self, row_indices: Any, gene_sim_idx: Any) -> dict[str, Any] | None:
        """Zero-tuple NumPy index extraction for supplementary family site indices (`R-11`)."""
        if row_indices is None or gene_sim_idx is None or not HAS_NUMPY or np is None:
            return None
        if len(row_indices) == 0:
            return {
                "size": 0,
                "sim_gi": np.empty(0, dtype=np.int32),
                "csr_gid": np.empty(0, dtype=np.int32),
                "tx_id": np.empty(0, dtype=np.int32),
                "us": np.empty(0, dtype=np.int32),
                "ue": np.empty(0, dtype=np.int32),
                "stype_id": np.empty(0, dtype=np.int32),
                "floats": np.empty((0, 5), dtype=np.float64),
                "genes_vocab": self.genes,
                "txs_vocab": self.txs,
                "stypes_vocab": self.stypes,
            }
        g_sub = self.gene_id_arr[row_indices]
        sim_gi = gene_sim_idx[g_sub]
        keep_mask = sim_gi >= 0
        if not bool(np.any(keep_mask)):
            return {
                "size": 0,
                "sim_gi": sim_gi[:0],
                "csr_gid": g_sub[:0],
                "tx_id": self.tx_id_arr[:0],
                "us": self.us_arr[:0],
                "ue": self.ue_arr[:0],
                "stype_id": self.stype_id_arr[:0],
                "floats": self.floats_arr[:0],
                "genes_vocab": self.genes,
                "txs_vocab": self.txs,
                "stypes_vocab": self.stypes,
            }
        keep = row_indices[keep_mask]
        return {
            "size": int(keep.size),
            "sim_gi": sim_gi[keep_mask],
            "csr_gid": self.gene_id_arr[keep],
            "tx_id": self.tx_id_arr[keep],
            "us": self.us_arr[keep],
            "ue": self.ue_arr[keep],
            "stype_id": self.stype_id_arr[keep],
            "floats": self.floats_arr[keep],
            "genes_vocab": self.genes,
            "txs_vocab": self.txs,
            "stypes_vocab": self.stypes,
        }

    def decode_expressed_slice(self, lo: int, hi: int, expr_mask: Any) -> list[SiteRecordTuple]:
        """Filter out unexpressed genes in C via `np.flatnonzero` before creating tuples (`E1`)."""
        if hi <= lo:
            return []
        if expr_mask is None or not HAS_NUMPY or np is None:
            return self.decode_slice(lo, hi)
        keep_rel = np.flatnonzero(expr_mask[self.gene_id_arr[lo:hi]])
        if keep_rel.size == 0:
            return []
        idx = lo + keep_rel
        genes = self.genes
        txs = self.txs
        stypes = self.stypes
        g_ids = self.gene_id_arr[idx].tolist()
        t_ids = self.tx_id_arr[idx].tolist()
        us_l = self.us_arr[idx].tolist()
        ue_l = self.ue_arr[idx].tolist()
        st_l = self.stype_id_arr[idx].tolist()
        fl_l = self.floats_arr[idx].tolist()
        isnan = math.isnan
        return [
            (
                genes[g_ids[k]],
                txs[t_ids[k]],
                us_l[k],
                ue_l[k],
                stypes[st_l[k]],
                fl_l[k][0],
                fl_l[k][1],
                fl_l[k][2],
                fl_l[k][3],
                (None if isnan(fl_l[k][4]) else fl_l[k][4]),
            )
            for k in range(len(g_ids))
        ]

    def decode_expressed_indices(self, row_indices: Any, expr_mask: Any) -> list[SiteRecordTuple]:
        """Filter precomputed `int32` supplementary row indices by `expr_mask` in C (`E1`)."""
        if row_indices is None or len(row_indices) == 0:
            return []
        if expr_mask is not None and HAS_NUMPY and np is not None:
            keep = row_indices[expr_mask[self.gene_id_arr[row_indices]]]
        else:
            keep = row_indices
        if len(keep) == 0:
            return []
        genes = self.genes
        txs = self.txs
        stypes = self.stypes
        g_ids = self.gene_id_arr[keep].tolist()
        t_ids = self.tx_id_arr[keep].tolist()
        us_l = self.us_arr[keep].tolist()
        ue_l = self.ue_arr[keep].tolist()
        st_l = self.stype_id_arr[keep].tolist()
        fl_l = self.floats_arr[keep].tolist()
        isnan = math.isnan
        return [
            (
                genes[g_ids[k]],
                txs[t_ids[k]],
                us_l[k],
                ue_l[k],
                stypes[st_l[k]],
                fl_l[k][0],
                fl_l[k][1],
                fl_l[k][2],
                fl_l[k][3],
                (None if isnan(fl_l[k][4]) else fl_l[k][4]),
            )
            for k in range(len(g_ids))
        ]


class _CsrRowSliceSeq(Sequence[SiteRecordTuple]):
    __slots__ = ("_b", "_lo", "_hi")

    def __init__(self, backing: _CsrTableBacking, lo: int, hi: int) -> None:
        self._b = backing
        self._lo = lo
        self._hi = hi

    def __len__(self) -> int:
        return self._hi - self._lo

    def __getitem__(self, idx: int | slice) -> Any:
        n = self._hi - self._lo
        if isinstance(idx, slice):
            start, stop, step = idx.indices(n)
            if step == 1:
                return self._b.decode_slice(self._lo + start, self._lo + stop)
            return [self._b.decode_row(self._lo + i) for i in range(start, stop, step)]
        i = idx if idx >= 0 else n + idx
        if i < 0 or i >= n:
            raise IndexError(idx)
        return self._b.decode_row(self._lo + i)

    def __iter__(self) -> Iterator[SiteRecordTuple]:
        return iter(self._b.decode_slice(self._lo, self._hi))


class CsrOwnerSiteMap(Mapping[str, Sequence[SiteRecordTuple]]):
    """Drop-in `Mapping[owner, Sequence[SiteRecordTuple]]` (`by_family` or `by_guide`) backed by `mmap` CSR arrays."""

    __slots__ = ("_b",)

    def __init__(self, backing: _CsrTableBacking | None) -> None:
        self._b = backing

    def __bool__(self) -> bool:
        return self._b is not None and len(self._b.owners) > 0

    def __len__(self) -> int:
        return len(self._b.owners) if self._b is not None else 0

    def __contains__(self, key: object) -> bool:
        return self._b is not None and isinstance(key, str) and key in self._b.owner_to_id

    def __getitem__(self, key: str) -> Sequence[SiteRecordTuple]:
        if self._b is None:
            raise KeyError(key)
        oid = self._b.owner_to_id.get(key)
        if oid is None:
            raise KeyError(key)
        lo = int(self._b.owner_indptr[oid])
        hi = int(self._b.owner_indptr[oid + 1])
        return _CsrRowSliceSeq(self._b, lo, hi)

    def __iter__(self) -> Iterator[str]:
        return iter(self._b.owners) if self._b is not None else iter(())

    @property
    def backing(self) -> _CsrTableBacking | None:
        return self._b

    def get_owner_bounds(self, key: str) -> tuple[int, int] | None:
        if self._b is None:
            return None
        oid = self._b.owner_to_id.get(key)
        if oid is None:
            return None
        return int(self._b.owner_indptr[oid]), int(self._b.owner_indptr[oid + 1])


class CsrPairSiteMap(Mapping[tuple[str, str], Sequence[SiteRecordTuple]]):
    """Drop-in `Mapping[(owner, gene), Sequence[SiteRecordTuple]]` (`by_family_gene` or `by_guide_gene`)."""

    __slots__ = ("_b",)

    def __init__(self, backing: _CsrTableBacking | None) -> None:
        self._b = backing

    def __bool__(self) -> bool:
        return self._b is not None and int(self._b.pair_gene_ids.shape[0]) > 0

    def __len__(self) -> int:
        return int(self._b.pair_gene_ids.shape[0]) if self._b is not None else 0

    def _resolve_pair_idx(self, key: object) -> int | None:
        if self._b is None or not isinstance(key, tuple) or len(key) != 2:
            return None
        oid = self._b.owner_to_id.get(key[0])
        if oid is None:
            return None
        gid = self._b.gene_to_id.get(key[1])
        if gid is None:
            return None
        p_lo = int(self._b.owner_pair_indptr[oid])
        p_hi = int(self._b.owner_pair_indptr[oid + 1])
        if p_hi <= p_lo:
            return None
        sub_g = self._b.pair_gene_ids[p_lo:p_hi]
        pos = int(np.searchsorted(sub_g, gid))
        if pos < (p_hi - p_lo) and int(sub_g[pos]) == gid:
            return p_lo + pos
        return None

    def __contains__(self, key: object) -> bool:
        return self._resolve_pair_idx(key) is not None

    def __getitem__(self, key: tuple[str, str]) -> Sequence[SiteRecordTuple]:
        pidx = self._resolve_pair_idx(key)
        if pidx is None or self._b is None:
            raise KeyError(key)
        lo = int(self._b.pair_indptr[pidx])
        hi = int(self._b.pair_indptr[pidx + 1])
        return _CsrRowSliceSeq(self._b, lo, hi)

    def __iter__(self) -> Iterator[tuple[str, str]]:
        if self._b is None:
            return iter(())
        owners = self._b.owners
        genes = self._b.genes
        return ((owners[int(o)], genes[int(g)]) for o, g in zip(self._b.pair_owner_ids.tolist(), self._b.pair_gene_ids.tolist()))


class CsrGeneOwnerSiteMap(Mapping[str, list[tuple[str, SiteRecordTuple]]]):
    """Drop-in `Mapping[gene, list[(owner, SiteRecordTuple)]]` (`by_gene_family` or `by_gene_guide`)."""

    __slots__ = ("_b",)

    def __init__(self, backing: _CsrTableBacking | None) -> None:
        self._b = backing

    def __bool__(self) -> bool:
        return self._b is not None and len(self._b.genes) > 0

    def __len__(self) -> int:
        return len(self._b.genes) if self._b is not None else 0

    def __contains__(self, key: object) -> bool:
        if self._b is None or not isinstance(key, str):
            return False
        gid = self._b.gene_to_id.get(key)
        if gid is None:
            return False
        return int(self._b.gene_rev_indptr[gid + 1]) > int(self._b.gene_rev_indptr[gid])

    def __getitem__(self, key: str) -> list[tuple[str, SiteRecordTuple]]:
        if self._b is None:
            raise KeyError(key)
        gid = self._b.gene_to_id.get(key)
        if gid is None:
            raise KeyError(key)
        lo = int(self._b.gene_rev_indptr[gid])
        hi = int(self._b.gene_rev_indptr[gid + 1])
        if hi <= lo:
            raise KeyError(key)
        owners = self._b.owners
        r_idxs = self._b.gene_rev_row_idx[lo:hi].tolist()
        o_ids = self._b.gene_rev_owner_id[lo:hi].tolist()
        return [(owners[o_ids[k]], self._b.decode_row(r_idxs[k])) for k in range(hi - lo)]

    def __iter__(self) -> Iterator[str]:
        if self._b is None:
            return iter(())
        indptr = self._b.gene_rev_indptr
        return (g for i, g in enumerate(self._b.genes) if int(indptr[i + 1]) > int(indptr[i]))


def _verify_regular_user_file(p: Path) -> bool:
    try:
        st = os.lstat(p)
        if stat.S_ISLNK(st.st_mode) or not stat.S_ISREG(st.st_mode):
            return False
        if hasattr(os, "getuid") and st.st_uid != os.getuid():
            return False
        return True
    except OSError:
        return False


def _csr_cache_dir_for_hash(db_hash: str) -> Path | None:
    root = get_secure_user_cache_dir()
    if root is None or not db_hash:
        return None
    safe_h = str(db_hash).replace("sha256:", "")[:32]
    if not safe_h.isalnum():
        return None
    return root / f"csr_sites_v{CSR_STORE_FORMAT_VERSION}_{safe_h}"


def _serialize_owner_dict_to_csr(
    by_owner: dict[str, list[SiteRecordTuple]],
    prefix: str,
    target_dir: Path,
) -> dict[str, Any]:
    assert HAS_NUMPY and np is not None
    owners = sorted(by_owner.keys())
    all_genes_set: set[str] = set()
    for recs_g in by_owner.values():
        for rec_g in recs_g:
            all_genes_set.add(rec_g[0])
    genes_list: list[str] = sorted(all_genes_set)
    gene_vocab: dict[str, int] = {gn_k: i_g for i_g, gn_k in enumerate(genes_list)}
    tx_vocab: dict[str, int] = {"": 0}
    stype_vocab: dict[str, int] = {"": 0}
    txs_list: list[str] = [""]
    stypes_list: list[str] = [""]

    owner_indptr = [0]
    owner_pair_indptr = [0]
    pair_owner_ids: list[int] = []
    pair_gene_ids: list[int] = []
    pair_indptr = [0]

    gene_ids_col: list[int] = []
    tx_ids_col: list[int] = []
    us_col: list[int] = []
    ue_col: list[int] = []
    stype_col: list[int] = []
    floats_col: list[tuple[float, float, float, float, float]] = []

    row_cursor = 0
    for oid, own in enumerate(owners):
        recs = by_owner[own]
        # Group by ascending `gid` within each owner so `pair_gene_ids[p_lo:p_hi]` supports zero-dict `mmap` binary search (`P2-1`)
        by_gid: dict[int, list[SiteRecordTuple]] = {}
        for rec in recs:
            by_gid.setdefault(gene_vocab[rec[0]], []).append(rec)
        for gid in sorted(by_gid):
            pair_owner_ids.append(oid)
            pair_gene_ids.append(gid)
            for rec in by_gid[gid]:
                _gn, tx, us, ue, stp, ucs, wcs, dair, ka_r, r_kd = rec
                tid = tx_vocab.get(tx)
                if tid is None:
                    tid = len(txs_list)
                    tx_vocab[tx] = tid
                    txs_list.append(tx)
                sid = stype_vocab.get(stp)
                if sid is None:
                    sid = len(stypes_list)
                    stype_vocab[stp] = sid
                    stypes_list.append(stp)
                gene_ids_col.append(gid)
                tx_ids_col.append(tid)
                us_col.append(int(us))
                ue_col.append(int(ue))
                stype_col.append(sid)
                floats_col.append(
                    (float(ucs), float(wcs), float(dair), float(ka_r), (math.nan if r_kd is None else float(r_kd)))
                )
                row_cursor += 1
            pair_indptr.append(row_cursor)
        owner_pair_indptr.append(len(pair_gene_ids))
        owner_indptr.append(row_cursor)

    n_genes = len(genes_list)
    rev_buckets_row: list[list[int]] = [[] for _ in range(n_genes)]
    rev_buckets_own: list[list[int]] = [[] for _ in range(n_genes)]
    for oid in range(len(owners)):
        for r_i in range(owner_indptr[oid], owner_indptr[oid + 1]):
            g_i = gene_ids_col[r_i]
            rev_buckets_row[g_i].append(r_i)
            rev_buckets_own[g_i].append(oid)

    gene_rev_indptr = [0]
    gene_rev_row_idx: list[int] = []
    gene_rev_owner_id: list[int] = []
    for g_i in range(n_genes):
        gene_rev_row_idx.extend(rev_buckets_row[g_i])
        gene_rev_owner_id.extend(rev_buckets_own[g_i])
        gene_rev_indptr.append(len(gene_rev_row_idx))

    arr_specs = {
        "owner_indptr": np.asarray(owner_indptr, dtype=np.int32),
        "owner_pair_indptr": np.asarray(owner_pair_indptr, dtype=np.int32),
        "pair_owner_ids": np.asarray(pair_owner_ids, dtype=np.int32),
        "pair_gene_ids": np.asarray(pair_gene_ids, dtype=np.int32),
        "pair_indptr": np.asarray(pair_indptr, dtype=np.int32),
        "gene_id": np.asarray(gene_ids_col, dtype=np.int32),
        "tx_id": np.asarray(tx_ids_col, dtype=np.int32),
        "us": np.asarray(us_col, dtype=np.int32),
        "ue": np.asarray(ue_col, dtype=np.int32),
        "stype_id": np.asarray(stype_col, dtype=np.uint16),
        "floats": (
            np.asarray(floats_col, dtype=np.float64)
            if floats_col
            else np.zeros((0, 5), dtype=np.float64)
        ),
        "gene_rev_indptr": np.asarray(gene_rev_indptr, dtype=np.int32),
        "gene_rev_row_idx": np.asarray(gene_rev_row_idx, dtype=np.int32),
        "gene_rev_owner_id": np.asarray(gene_rev_owner_id, dtype=np.int32),
    }
    for name, arr in arr_specs.items():
        np.save(target_dir / f"{prefix}_{name}.npy", arr, allow_pickle=False)

    return {
        "owners": owners,
        "genes": genes_list,
        "txs": txs_list,
        "stypes": stypes_list,
        "rowCount": row_cursor,
    }


def _mmap_load_backing(prefix: str, meta_tbl: dict[str, Any], store_dir: Path) -> _CsrTableBacking | None:
    if not HAS_NUMPY or np is None or int(meta_tbl.get("rowCount", 0)) <= 0:
        return None
    names = (
        "owner_indptr",
        "owner_pair_indptr",
        "pair_owner_ids",
        "pair_gene_ids",
        "pair_indptr",
        "gene_id",
        "tx_id",
        "us",
        "ue",
        "stype_id",
        "floats",
        "gene_rev_indptr",
        "gene_rev_row_idx",
        "gene_rev_owner_id",
    )
    loaded: dict[str, Any] = {}
    for nm in names:
        fp = store_dir / f"{prefix}_{nm}.npy"
        if not _verify_regular_user_file(fp):
            return None
        loaded[nm] = np.load(fp, mmap_mode="r", allow_pickle=False)
    return _CsrTableBacking(
        owners=tuple(meta_tbl["owners"]),
        genes=tuple(meta_tbl["genes"]),
        txs=tuple(meta_tbl["txs"]),
        stypes=tuple(meta_tbl["stypes"]),
        owner_indptr=loaded["owner_indptr"],
        owner_pair_indptr=loaded["owner_pair_indptr"],
        pair_owner_ids=loaded["pair_owner_ids"],
        pair_gene_ids=loaded["pair_gene_ids"],
        pair_indptr=loaded["pair_indptr"],
        gene_id_arr=loaded["gene_id"],
        tx_id_arr=loaded["tx_id"],
        us_arr=loaded["us"],
        ue_arr=loaded["ue"],
        stype_id_arr=loaded["stype_id"],
        floats_arr=loaded["floats"],
        gene_rev_indptr=loaded["gene_rev_indptr"],
        gene_rev_row_idx=loaded["gene_rev_row_idx"],
        gene_rev_owner_id=loaded["gene_rev_owner_id"],
    )


def try_load_csr_mmap_site_bundle(db_hash: str) -> dict[str, Any] | None:
    """Load an existing verified CSR `mmap` site bundle in `~15 ms` with zero `pickle` and shared OS pages."""
    if not HAS_NUMPY or np is None:
        return None
    sdir = _csr_cache_dir_for_hash(db_hash)
    if sdir is None or not sdir.is_dir():
        return None
    try:
        st_d = os.lstat(sdir)
        if stat.S_ISLNK(st_d.st_mode) or (hasattr(os, "getuid") and st_d.st_uid != os.getuid()):
            return None
        meta_p = sdir / "vocab_meta.json"
        if not _verify_regular_user_file(meta_p):
            return None
        meta = json.loads(meta_p.read_text(encoding="utf-8"))
        if (
            not isinstance(meta, dict)
            or meta.get("formatVersion") != CSR_STORE_FORMAT_VERSION
            or meta.get("dbContentHash") != db_hash
        ):
            return None
        fam_b = _mmap_load_backing("fam", meta.get("family") or {}, sdir)
        gui_b = _mmap_load_backing("gui", meta.get("guide") or {}, sdir)
        if fam_b is None and gui_b is None:
            return None
        return {
            "has_sites": bool(fam_b is not None or gui_b is not None),
            "has_guide_sites": bool(gui_b is not None),
            "by_family": CsrOwnerSiteMap(fam_b),
            "by_family_gene": CsrPairSiteMap(fam_b),
            "by_gene_family": CsrGeneOwnerSiteMap(fam_b),
            "by_guide": CsrOwnerSiteMap(gui_b),
            "by_guide_gene": CsrPairSiteMap(gui_b),
            "by_gene_guide": CsrGeneOwnerSiteMap(gui_b),
            "storageBackend": "csr_mmap_v1",
            "dbContentHash": db_hash,
        }
    except Exception:
        return None


def save_and_mmap_csr_site_bundle(
    db_hash: str,
    by_family: dict[str, list[SiteRecordTuple]],
    by_guide: dict[str, list[SiteRecordTuple]],
) -> dict[str, Any] | None:
    """Atomically write CSR `.npy` tables (`allow_pickle=False`) into user-owned `0700` cache and return `mmap` views."""
    if not HAS_NUMPY or np is None or (not by_family and not by_guide):
        return None
    sdir = _csr_cache_dir_for_hash(db_hash)
    if sdir is None:
        return None
    tmp_dir = sdir.with_name(f"{sdir.name}.tmp.{os.getpid()}")
    try:
        if tmp_dir.exists():
            shutil.rmtree(tmp_dir, ignore_errors=True)
        tmp_dir.mkdir(mode=0o700, parents=True, exist_ok=False)
        fam_meta = _serialize_owner_dict_to_csr(by_family, "fam", tmp_dir) if by_family else {"rowCount": 0}
        gui_meta = _serialize_owner_dict_to_csr(by_guide, "gui", tmp_dir) if by_guide else {"rowCount": 0}
        meta_doc = {
            "formatVersion": CSR_STORE_FORMAT_VERSION,
            "dbContentHash": db_hash,
            "family": fam_meta,
            "guide": gui_meta,
        }
        meta_tmp = tmp_dir / "vocab_meta.json"
        fd = os.open(str(meta_tmp), os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(meta_doc, separators=(",", ":")))
        if sdir.exists():
            race_loaded = try_load_csr_mmap_site_bundle(db_hash)
            if race_loaded is not None:
                shutil.rmtree(tmp_dir, ignore_errors=True)
                return race_loaded
            shutil.rmtree(sdir, ignore_errors=True)
        os.replace(tmp_dir, sdir)
    except OSError:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        return None
    return try_load_csr_mmap_site_bundle(db_hash)
