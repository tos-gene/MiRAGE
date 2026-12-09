"""Compiler-Free Pure-Python Kent BigWig v4 Binary Reader (`mirage_core/bigwig_pure.py`).

Provides a drop-in pure-Python (`struct` + `zlib`) fallback for `pyBigWig.open(path)` supporting
`.chroms()` and `.intervals(chrom)` over UCSC/Kent BigWig v3/v4 files (`magic = 0x888FFC26`),
eliminating hard C-compiler dependencies when running `scripts/prepare_geo_hek293t.py` (`EXT-02`).
"""
from __future__ import annotations

from dataclasses import dataclass
import io
from pathlib import Path
import struct
from typing import BinaryIO, Iterator
import zlib

BIGWIG_MAGIC_LE = 0x888FFC26
BIGWIG_MAGIC_BE = 0x26FC8F88
BPT_MAGIC = 0x78CA8C91
CIR_MAGIC = 0x2468ACE0


class _TarSliceFileObj:
    """Seekable read-only binary view over a contiguous member slice `[offset, offset + size)` inside an uncompressed `.tar` (`P2-6`)."""

    __slots__ = ("_fh", "_offset", "_size", "_pos")

    def __init__(self, tar_path: str | Path, offset: int, size: int) -> None:
        self._fh = Path(tar_path).open("rb")
        self._offset = int(offset)
        self._size = max(0, int(size))
        self._pos = 0

    def seek(self, pos: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            target = int(pos)
        elif whence == io.SEEK_CUR:
            target = self._pos + int(pos)
        elif whence == io.SEEK_END:
            target = self._size + int(pos)
        else:
            raise ValueError(f"Unsupported whence={whence}")
        self._pos = max(0, min(self._size, target))
        return self._pos

    def tell(self) -> int:
        return self._pos

    def read(self, n: int = -1) -> bytes:
        rem = self._size - self._pos
        if rem <= 0:
            return b""
        to_read = rem if (n is None or n < 0 or n > rem) else int(n)
        self._fh.seek(self._offset + self._pos)
        data = self._fh.read(to_read)
        self._pos += len(data)
        return data

    def close(self) -> None:
        if getattr(self, "_fh", None) is not None:
            self._fh.close()


@dataclass(frozen=True)
class TarTrackSlice:
    """Pickleable descriptor for a BigWig member inside an uncompressed `.tar` archive (`0 B` disk extraction, `P2-6`)."""

    tar_path: Path
    offset: int
    size: int
    member_name: str = ""

    def open_reader(self) -> PureBigWigReader:
        label = f"{self.tar_path}:{self.member_name or self.offset}"
        return PureBigWigReader(_TarSliceFileObj(self.tar_path, self.offset, self.size), label=label, close_fileobj=True)


class PureBigWigReader:
    """Read-only pure-Python Kent BigWig reader implementing `.chroms()`, `.iter_intervals(chrom)`, and `.intervals(chrom)`."""

    def __init__(
        self,
        path_or_fileobj: str | Path | BinaryIO | _TarSliceFileObj,
        *,
        label: str | None = None,
        close_fileobj: bool = True,
    ) -> None:
        if isinstance(path_or_fileobj, (str, Path)):
            self._path: Path | None = Path(path_or_fileobj)
            self._label = label or str(self._path)
            self._fh: Any = self._path.open("rb")
            self._close_fh = True
        else:
            self._path = None
            self._label = label or repr(path_or_fileobj)
            self._fh = path_or_fileobj
            self._close_fh = bool(close_fileobj)
        self._fh.seek(0)
        hdr = self._fh.read(64)
        if len(hdr) < 64:
            if self._close_fh:
                self._fh.close()
            raise ValueError(f"Truncated BigWig header in {self._label}")
        magic_le = struct.unpack_from("<I", hdr, 0)[0]
        if magic_le == BIGWIG_MAGIC_LE:
            self._endian = "<"
        elif magic_le == BIGWIG_MAGIC_BE:
            self._endian = ">"
        else:
            if self._close_fh:
                self._fh.close()
            raise ValueError(f"Invalid BigWig magic {hex(magic_le)} in {self._label}")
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
        if getattr(self, "_close_fh", True) and getattr(self, "_fh", None) is not None:
            self._fh.close()

    def chroms(self) -> dict[str, int]:
        return dict(self._chrom_sizes)

    def _parse_chrom_bpt(self) -> None:
        e = self._endian
        self._fh.seek(self._chrom_tree_offset)
        bpt_hdr = self._fh.read(32)
        magic, _block_sz, key_sz, val_sz, _item_cnt, _res = struct.unpack(f"{e}IIIIQQ", bpt_hdr)
        if magic != BPT_MAGIC or val_sz != 8:
            raise ValueError(f"Invalid BigWig chromosome B+tree in {self._label}")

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
            raise ValueError(f"Invalid BigWig R-tree magic in {self._label}")
        keyed_blocks: list[tuple[int, int, int, int]] = []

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
                        keyed_blocks.append((int(s_cid), int(s_b), int(d_off), int(d_sz)))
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
        keyed_blocks.sort()
        seen_offs: set[tuple[int, int]] = set()
        ordered: list[tuple[int, int]] = []
        for _sc, _sb, d_off, d_sz in keyed_blocks:
            pair = (d_off, d_sz)
            if pair not in seen_offs:
                seen_offs.add(pair)
                ordered.append(pair)
        return ordered

    def iter_intervals(self, chrom: str) -> Iterator[tuple[int, int, float]] | None:
        """Stream `(start, end, val)` block-by-block (`~64 KiB` working set instead of whole-chromosome tuple lists, `P2-6`)."""
        if chrom not in self._chrom_name_to_id:
            return None
        target_cid = self._chrom_name_to_id[chrom]
        csize = self._chrom_sizes[chrom]
        blocks = self._collect_rtree_blocks(target_cid, csize)

        def _stream() -> Iterator[tuple[int, int, float]]:
            if not blocks:
                return
            e = self._endian
            is_compressed = self._uncompress_buf_size > 0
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
                            yield from sec_type1.iter_unpack(mv[pos:end_pos])
                        off = end_pos
                    elif sec_type == 2:  # variableStep: (start, val) with fixed span
                        end_pos = pos + item_cnt * 8
                        if end_pos > buf_len:
                            break
                        if cid == target_cid and item_cnt > 0:
                            span = int(item_span)
                            for s, val in sec_type2.iter_unpack(mv[pos:end_pos]):
                                yield (s, s + span, val)
                        off = end_pos
                    elif sec_type == 3:  # fixedStep: (val,) with start + i * step and span
                        end_pos = pos + item_cnt * 4
                        if end_pos > buf_len:
                            break
                        if cid == target_cid and item_cnt > 0:
                            span = int(item_span)
                            step = int(item_step)
                            base_s = int(chrom_start)
                            for i, (val,) in enumerate(sec_type3.iter_unpack(mv[pos:end_pos])):
                                yield (base_s + i * step, base_s + i * step + span, val)
                        off = end_pos
                    else:
                        break

        return _stream()

    def intervals(self, chrom: str) -> list[tuple[int, int, float]] | None:
        it = self.iter_intervals(chrom)
        return None if it is None else list(it)


def open_bigwig_any_backend(path_or_track: str | Path | TarTrackSlice):
    """Open a BigWig file or `.tar` slice (`TarTrackSlice`), preferring C `pyBigWig` for disk files and `PureBigWigReader` for tar slices."""
    if isinstance(path_or_track, TarTrackSlice):
        return path_or_track.open_reader()
    try:
        import pyBigWig  # type: ignore

        return pyBigWig.open(str(path_or_track))
    except ImportError:
        return PureBigWigReader(path_or_track)
