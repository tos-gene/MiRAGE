"""Compiler-Free Pure-Python Kent BigWig v4 Binary Reader (`mirage_core/bigwig_pure.py`).

Provides a drop-in pure-Python (`struct` + `zlib`) fallback for `pyBigWig.open(path)` supporting
`.chroms()` and `.intervals(chrom)` over UCSC/Kent BigWig v3/v4 files (`magic = 0x888FFC26`),
eliminating hard C-compiler dependencies when running `scripts/prepare_geo_hek293t.py` (`EXT-02`).
"""
from __future__ import annotations

from pathlib import Path
import struct
from typing import Iterator
import zlib

BIGWIG_MAGIC_LE = 0x888FFC26
BIGWIG_MAGIC_BE = 0x26FC8F88
BPT_MAGIC = 0x78CA8C91
CIR_MAGIC = 0x2468ACE0


class PureBigWigReader:
    """Read-only pure-Python Kent BigWig reader implementing `.chroms()` and `.intervals(chrom)`."""

    def __init__(self, path: str | Path) -> None:
        self._path = Path(path)
        self._fh = self._path.open("rb")
        hdr = self._fh.read(64)
        if len(hdr) < 64:
            self._fh.close()
            raise ValueError(f"Truncated BigWig header in {self._path}")
        magic_le = struct.unpack_from("<I", hdr, 0)[0]
        if magic_le == BIGWIG_MAGIC_LE:
            self._endian = "<"
        elif magic_le == BIGWIG_MAGIC_BE:
            self._endian = ">"
        else:
            self._fh.close()
            raise ValueError(f"Invalid BigWig magic {hex(magic_le)} in {self._path}")
        e = self._endian
        (
            _magic,
            self._version,
            self._zoom_levels,
            self._chrom_tree_offset,
            self._full_data_offset,
            self._full_index_offset,
            _field_cnt,
            _def_field_cnt,
            _auto_sql_off,
            _total_summary_off,
            self._uncompress_buf_size,
            _ext_off,
        ) = struct.unpack_from(f"{e}IHHQQQHHQQIQ", hdr, 0)
        self._chrom_sizes: dict[str, int] = {}
        self._chrom_name_to_id: dict[str, int] = {}
        self._parse_chrom_bpt()

    def __enter__(self) -> PureBigWigReader:
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def close(self) -> None:
        if getattr(self, "_fh", None) is not None:
            self._fh.close()

    def chroms(self) -> dict[str, int]:
        return dict(self._chrom_sizes)

    def _parse_chrom_bpt(self) -> None:
        e = self._endian
        self._fh.seek(self._chrom_tree_offset)
        bpt_hdr = self._fh.read(32)
        magic, _block_sz, key_sz, val_sz, _item_cnt, _res = struct.unpack(f"{e}IIIIQQ", bpt_hdr)
        if magic != BPT_MAGIC or val_sz != 8:
            raise ValueError(f"Invalid BigWig chromosome B+tree in {self._path}")

        def _walk_bpt(offset: int) -> None:
            self._fh.seek(offset)
            is_leaf, _pad, cnt = struct.unpack(f"{e}BBH", self._fh.read(4))
            if is_leaf:
                rec_sz = key_sz + 8
                raw = self._fh.read(cnt * rec_sz)
                for i in range(cnt):
                    base = i * rec_sz
                    name = raw[base: base + key_sz].split(b"\x00", 1)[0].decode("utf-8", errors="replace")
                    cid, csize = struct.unpack_from(f"{e}II", raw, base + key_sz)
                    self._chrom_sizes[name] = int(csize)
                    self._chrom_name_to_id[name] = int(cid)
            else:
                rec_sz = key_sz + 8
                raw = self._fh.read(cnt * rec_sz)
                child_offsets = [struct.unpack_from(f"{e}Q", raw, i * rec_sz + key_sz)[0] for i in range(cnt)]
                for child_off in child_offsets:
                    _walk_bpt(child_off)

        _walk_bpt(self._chrom_tree_offset + 32)

    def _collect_rtree_blocks(self, chrom_id: int, chrom_size: int) -> list[tuple[int, int]]:
        e = self._endian
        self._fh.seek(self._full_index_offset)
        rt_hdr = self._fh.read(48)
        magic = struct.unpack_from(f"{e}I", rt_hdr, 0)[0]
        if magic != CIR_MAGIC:
            raise ValueError(f"Invalid BigWig R-tree magic in {self._path}")
        blocks: list[tuple[int, int]] = []

        def _overlaps(s_cid: int, s_base: int, e_cid: int, e_base: int) -> bool:
            if chrom_id < s_cid or chrom_id > e_cid:
                return False
            if s_cid == chrom_id and s_base >= chrom_size:
                return False
            if e_cid == chrom_id and e_base <= 0:
                return False
            return True

        def _walk_rtree(offset: int) -> None:
            self._fh.seek(offset)
            is_leaf, _pad, cnt = struct.unpack(f"{e}BBH", self._fh.read(4))
            if is_leaf:
                raw = self._fh.read(cnt * 32)
                for i in range(cnt):
                    s_cid, s_b, e_cid, e_b, d_off, d_sz = struct.unpack_from(f"{e}IIIIQQ", raw, i * 32)
                    if _overlaps(s_cid, s_b, e_cid, e_b):
                        blocks.append((int(d_off), int(d_sz)))
            else:
                raw = self._fh.read(cnt * 24)
                children: list[int] = []
                for i in range(cnt):
                    s_cid, s_b, e_cid, e_b, c_off = struct.unpack_from(f"{e}IIIIQ", raw, i * 24)
                    if _overlaps(s_cid, s_b, e_cid, e_b):
                        children.append(int(c_off))
                for c_off in children:
                    _walk_rtree(c_off)

        _walk_rtree(self._full_index_offset + 48)
        return sorted(set(blocks))

    def intervals(self, chrom: str) -> list[tuple[int, int, float]] | None:
        if chrom not in self._chrom_name_to_id:
            return None
        target_cid = self._chrom_name_to_id[chrom]
        csize = self._chrom_sizes[chrom]
        blocks = self._collect_rtree_blocks(target_cid, csize)
        if not blocks:
            return []
        e = self._endian
        is_compressed = self._uncompress_buf_size > 0
        out: list[tuple[int, int, float]] = []
        unpack_hdr = struct.Struct(f"{e}IIIIIBBH").unpack_from
        sec_type1 = struct.Struct(f"{e}IIf")
        sec_type2 = struct.Struct(f"{e}If")
        sec_type3 = struct.Struct(f"{e}f")

        for d_off, d_sz in blocks:
            self._fh.seek(d_off)
            raw_chunk = self._fh.read(d_sz)
            buf = zlib.decompress(raw_chunk) if is_compressed else raw_chunk
            mv = memoryview(buf)
            buf_len = len(mv)
            off = 0
            while off + 24 <= buf_len:
                cid, chrom_start, _chrom_end, item_step, item_span, sec_type, _res, item_cnt = unpack_hdr(mv, off)
                pos = off + 24
                if sec_type == 1:  # bedGraph: (start, end, val)
                    end_pos = pos + item_cnt * 12
                    if end_pos > buf_len:
                        break
                    if cid == target_cid and item_cnt > 0:
                        out.extend(sec_type1.iter_unpack(mv[pos:end_pos]))
                    off = end_pos
                elif sec_type == 2:  # variableStep: (start, val) with fixed span
                    end_pos = pos + item_cnt * 8
                    if end_pos > buf_len:
                        break
                    if cid == target_cid and item_cnt > 0:
                        span = int(item_span)
                        out.extend((s, s + span, val) for s, val in sec_type2.iter_unpack(mv[pos:end_pos]))
                    off = end_pos
                elif sec_type == 3:  # fixedStep: (val,) with start + i * step and span
                    end_pos = pos + item_cnt * 4
                    if end_pos > buf_len:
                        break
                    if cid == target_cid and item_cnt > 0:
                        span = int(item_span)
                        step = int(item_step)
                        base_s = int(chrom_start)
                        out.extend(
                            (base_s + i * step, base_s + i * step + span, val)
                            for i, (val,) in enumerate(sec_type3.iter_unpack(mv[pos:end_pos]))
                        )
                    off = end_pos
                else:
                    break
        return out


def open_bigwig_any_backend(path: str | Path):
    """Prefer C `pyBigWig` if installed; otherwise seamlessly use `PureBigWigReader`."""
    try:
        import pyBigWig  # type: ignore

        return pyBigWig.open(str(path))
    except ImportError:
        return PureBigWigReader(path)
