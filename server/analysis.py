from __future__ import annotations

import base64
import csv
import gzip
import hashlib
import heapq
import io
import json
import math
import os
import random
import re
import sqlite3
import uuid
from zipfile import BadZipFile, ZipFile
from collections import Counter, deque
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


NAME_HEADERS = {
    "mirna",
    "mirna_name",
    "mirna id",
    "mirna_id",
    "name",
    "id",
    "gene",
    "gene_symbol",
}

VALUE_HEADERS = {
    "expression",
    "value",
    "count",
    "counts",
    "read_count",
    "reads",
    "rpm",
    "tpm",
    "signal",
    "intensity",
}

JOB_ID_RE = re.compile(r"^[a-f0-9]{32}$")
RESULT_FILENAME_RE = re.compile(r"^[A-Za-z0-9_.-]{1,180}\.csv$")
CSV_FORMULA_PREFIXES = ("=", "+", "-", "@", "\t", "\r")
MAX_MIRNA_INPUT_ROWS = 200_000
MAX_MIRNA_MOLECULES = 100_000
MAX_MRNA_MOLECULES = 1_000_000
MAX_RANDOM_SEED = 2**32 - 1
MIN_SEQUENCE_MATCH_LENGTH = 18
MAX_SEQUENCE_LINE_CHARS = 1_000_000
MAX_SEQUENCE_ASSIGNMENT_CACHE = 250_000
MAX_INLINE_DECOMPRESSED_BYTES = 128 * 1024 * 1024
MAX_ARCHIVE_MEMBERS = 2_000
MAX_ARCHIVE_UNCOMPRESSED_BYTES = 20 * 1024 * 1024 * 1024
ROOT_DIR = Path(__file__).resolve().parents[1]
DEMO_HCT116_FASTQ = "HCT116_miRNA.fastq"
DEMO_INPUTS = {
    DEMO_HCT116_FASTQ: ROOT_DIR / "data" / "demo" / DEMO_HCT116_FASTQ,
}
MIRNA_NAMING_SCHEME = "miRBase/TargetScanHuman-8.0"
TOOL_NAME = "MiRAGE:MicroRNA and RNA matching Algorithm for Global transcriptome evaluator"


@dataclass(frozen=True)
class MirnaInputRow:
    raw_name: str
    canonical_name: str
    value: float


@dataclass(frozen=True)
class MirnaInputParseResult:
    rows: list[MirnaInputRow]
    warnings: list[str]
    input_format: str
    source_label: str


@dataclass(frozen=True)
class TargetCandidate:
    gene_symbol: str
    targetscan_family: str
    context_score: float | None
    context_score_percentile: float | None
    weighted_context_score: float | None
    weighted_context_score_percentile: float | None
    prediction_rank: int


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def name_key(value: str) -> str:
    value = value.strip().lower()
    value = value.replace("_", "-")
    value = re.sub(r"\s+", "", value)
    return value


def candidate_mirna_keys(raw_name: str) -> list[str]:
    key = name_key(raw_name)
    candidates = [key]
    if key.startswith("hsa-"):
        candidates.append(key[4:])
    else:
        candidates.append(f"hsa-{key}")
    candidates.append(key.replace("mir-", "mir"))
    candidates.append(key.replace("mir", "mir-"))
    seen: set[str] = set()
    ordered: list[str] = []
    for item in candidates:
        if item and item not in seen:
            ordered.append(item)
            seen.add(item)
    return ordered


def read_alias_map(conn: sqlite3.Connection) -> dict[str, tuple[str, ...]]:
    grouped: dict[str, set[str]] = {}
    for row in conn.execute("SELECT alias_key, canonical_name FROM mirna_name_map"):
        grouped.setdefault(row["alias_key"], set()).add(row["canonical_name"])
    legacy_table = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'mirna_legacy_name_map'"
    ).fetchone()
    if legacy_table:
        for row in conn.execute("SELECT alias_key, canonical_name FROM mirna_legacy_name_map"):
            grouped.setdefault(row["alias_key"], set()).add(row["canonical_name"])
    return {key: tuple(sorted(values)) for key, values in grouped.items()}


def normalize_mirna_names(
    raw_name: str,
    alias_map: dict[str, tuple[str, ...] | str],
) -> tuple[list[str], bool]:
    for key in candidate_mirna_keys(raw_name):
        if key in alias_map:
            mapped = alias_map[key]
            return ([mapped] if isinstance(mapped, str) else list(mapped)), True
    fallback = raw_name.strip()
    if not name_key(fallback).startswith("hsa-"):
        fallback = f"hsa-{fallback}"
    return [fallback], False


def normalize_mirna_name(
    raw_name: str,
    alias_map: dict[str, tuple[str, ...] | str],
) -> tuple[str, bool]:
    """Backward-compatible single-name helper; ambiguous aliases are rejected."""
    canonicals, matched = normalize_mirna_names(raw_name, alias_map)
    if len(canonicals) != 1:
        raise ValueError(f"miRNA name maps to multiple miRBase IDs: {raw_name}")
    return canonicals[0], matched


def parse_float(value: Any) -> float | None:
    if value is None:
        return None
    text = str(value).strip().replace(",", "")
    if not text:
        return None
    try:
        parsed = float(text)
    except ValueError:
        return None
    if not math.isfinite(parsed) or parsed < 0:
        return None
    return parsed


def sniff_dialect(text: str) -> csv.Dialect:
    sample = text[:4096]
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;")
    except csv.Error:
        dialect = csv.excel_tab if "\t" in sample else csv.excel
        return dialect


def looks_like_header(row: list[str]) -> bool:
    normalized = {cell.strip().lower() for cell in row}
    if normalized & NAME_HEADERS:
        return True
    if normalized & VALUE_HEADERS:
        return True
    return len(row) >= 2 and parse_float(row[1]) is None


def parse_mirna_table(
    text: str,
    alias_map: dict[str, tuple[str, ...]],
) -> tuple[list[MirnaInputRow], list[str]]:
    warnings: list[str] = []
    text = text.strip("\ufeff \n\r\t")
    if not text:
        raise ValueError("miRNA expression input is empty.")

    reader = csv.reader(io.StringIO(text), dialect=sniff_dialect(text))
    rows = [row for row in reader if any(cell.strip() for cell in row)]
    if not rows:
        raise ValueError("miRNA expression input has no readable rows.")
    if len(rows) > MAX_MIRNA_INPUT_ROWS:
        raise ValueError(f"miRNA expression input has too many rows; maximum is {MAX_MIRNA_INPUT_ROWS}.")

    header: list[str] | None = None
    data_rows = rows
    name_idx = 0
    value_idx = 1

    if looks_like_header(rows[0]):
        header = [cell.strip().lower() for cell in rows[0]]
        data_rows = rows[1:]
        for i, item in enumerate(header):
            if item in NAME_HEADERS:
                name_idx = i
                break
        for i, item in enumerate(header):
            if item in VALUE_HEADERS:
                value_idx = i
                break

    parsed: list[MirnaInputRow] = []
    for row_num, row in enumerate(data_rows, start=2 if header else 1):
        if len(row) <= max(name_idx, value_idx):
            warnings.append(f"Row {row_num} was skipped because it has fewer than two columns.")
            continue
        raw_name = row[name_idx].strip()
        value = parse_float(row[value_idx])
        if not raw_name or value is None:
            warnings.append(f"Row {row_num} was skipped because miRNA name or expression value is invalid.")
            continue
        canonicals, matched = normalize_mirna_names(raw_name, alias_map)
        if not matched:
            warnings.append(
                f"{raw_name} was not found in the human miRBase/TargetScan name map and was skipped."
            )
            continue
        if len(canonicals) > 1:
            warnings.append(
                f"{raw_name} maps to {len(canonicals)} miRBase IDs; expression was split equally."
            )
        share = value / len(canonicals)
        parsed.extend(
            MirnaInputRow(raw_name=raw_name, canonical_name=canonical, value=share)
            for canonical in canonicals
        )

    if not parsed:
        raise ValueError("No valid miRNA expression rows were found.")
    return parsed, warnings


def normalize_read_sequence(sequence: str) -> str:
    return re.sub(r"[^ACGTN]", "", sequence.strip().upper().replace("U", "T"))


def mirna_sequence_index(conn: sqlite3.Connection) -> tuple[dict[str, list[str]], list[int]]:
    rows = conn.execute(
        """
        SELECT DISTINCT canonical_name, sequence
        FROM mirna_sequence_map
        WHERE sequence IS NOT NULL AND sequence <> ''
          AND canonical_name GLOB 'hsa-*'
        ORDER BY canonical_name, sequence
        """
    ).fetchall()
    exact: dict[str, list[str]] = {}
    for row in rows:
        sequence = normalize_read_sequence(row["sequence"])
        if len(sequence) < MIN_SEQUENCE_MATCH_LENGTH:
            continue
        exact.setdefault(sequence, []).append(row["canonical_name"])
    lengths = sorted({len(sequence) for sequence in exact}, reverse=True)
    if not exact:
        raise ValueError("miRBase-compatible mature miRNA sequences are not loaded in the reference database.")
    return exact, lengths


def assign_read_to_mirnas(
    sequence: str,
    sequence_index: tuple[dict[str, list[str]], list[int]],
) -> list[str]:
    clean = normalize_read_sequence(sequence)
    if len(clean) < MIN_SEQUENCE_MATCH_LENGTH:
        return []
    exact, lengths = sequence_index
    for length in lengths:
        if len(clean) < length:
            continue
        prefix = clean[:length]
        if "N" in prefix:
            continue
        names = exact.get(prefix)
        if names:
            return names
    return []


def add_sequence_count(
    counts: dict[str, float],
    sequence: str,
    value: float,
    sequence_index: tuple[dict[str, list[str]], list[int]],
    stats: Counter,
    assignment_cache: dict[str, tuple[str, ...]] | None = None,
) -> None:
    stats["reads_seen"] += value
    names: list[str] | tuple[str, ...]
    cached = assignment_cache.get(sequence) if assignment_cache is not None else None
    if cached is not None:
        names = cached
        stats["assignment_cache_hits"] += 1
    else:
        names = assign_read_to_mirnas(sequence, sequence_index)
        if assignment_cache is not None:
            if len(assignment_cache) >= MAX_SEQUENCE_ASSIGNMENT_CACHE:
                assignment_cache.clear()
            assignment_cache[sequence] = tuple(names)
    if not names:
        stats["unmapped_reads"] += value
        return
    stats["mapped_reads"] += value
    if len(names) > 1:
        stats["ambiguous_reads"] += value
    share = value / len(names)
    for name in names:
        counts[name] = counts.get(name, 0.0) + share


def fasta_count_from_header(header: str) -> float:
    token = header.strip().split()[0]
    match = re.match(r"^\d+-(\d+)$", token)
    if match:
        return float(match.group(1))
    match = re.search(r"(?:count=|reads=|_x|[-_:])(\d+)$", token, flags=re.IGNORECASE)
    if match and not re.match(r"^[A-Za-z]{1,4}\d+$", token):
        return float(match.group(1))
    return 1.0


def parse_fasta_handle(
    handle: io.TextIOBase,
    sequence_index: tuple[dict[str, list[str]], list[int]],
) -> tuple[dict[str, float], Counter]:
    counts: dict[str, float] = {}
    stats: Counter = Counter()
    assignment_cache: dict[str, tuple[str, ...]] = {}
    header = ""
    sequence_parts: list[str] = []

    def flush_record() -> None:
        if not header or not sequence_parts:
            return
        add_sequence_count(
            counts,
            "".join(sequence_parts),
            fasta_count_from_header(header),
            sequence_index,
            stats,
            assignment_cache,
        )

    while True:
        raw_line = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        if not raw_line:
            break
        if len(raw_line) > MAX_SEQUENCE_LINE_CHARS:
            raise ValueError("FASTA input contains an excessively long line.")
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush_record()
            header = line[1:]
            sequence_parts = []
        else:
            sequence_parts.append(line)
    flush_record()
    return counts, stats


def parse_fastq_handle(
    handle: io.TextIOBase,
    sequence_index: tuple[dict[str, list[str]], list[int]],
) -> tuple[dict[str, float], Counter]:
    counts: dict[str, float] = {}
    stats: Counter = Counter()
    assignment_cache: dict[str, tuple[str, ...]] = {}
    while True:
        header = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        if not header:
            break
        sequence = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        plus = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        quality = handle.readline(MAX_SEQUENCE_LINE_CHARS + 1)
        if any(len(line) > MAX_SEQUENCE_LINE_CHARS for line in (header, sequence, plus, quality)):
            raise ValueError("FASTQ input contains an excessively long line.")
        if not sequence or not plus or not quality:
            stats["malformed_records"] += 1
            break
        if not header.startswith("@") or not plus.startswith("+"):
            stats["malformed_records"] += 1
            continue
        add_sequence_count(counts, sequence.strip(), 1.0, sequence_index, stats, assignment_cache)
        if stats["reads_seen"] and int(stats["reads_seen"]) % 5_000_000 == 0:
            print(f"  scanned {int(stats['reads_seen'])} FASTQ reads", flush=True)
    return counts, stats


def merge_sequence_counts(target: dict[str, float], source: dict[str, float]) -> None:
    for name, value in source.items():
        target[name] = target.get(name, 0.0) + value


def summarize_sequence_parse(
    counts: dict[str, float],
    stats: Counter,
    source_label: str,
    input_format: str,
) -> MirnaInputParseResult:
    if not counts:
        raise ValueError(f"No reads in {source_label} matched miRBase-compatible mature miRNA sequences.")
    warnings = [
        (
            f"{input_format} conversion: mapped {stats['mapped_reads']:.0f} of "
            f"{stats['reads_seen']:.0f} read molecules to {len(counts)} miRBase miRNAs."
        )
    ]
    if stats["unmapped_reads"]:
        warnings.append(
            f"{stats['unmapped_reads']:.0f} read molecules were not assigned to miRBase-compatible mature miRNAs."
        )
    if stats["ambiguous_reads"]:
        warnings.append(
            f"{stats['ambiguous_reads']:.0f} read molecules matched sequences assigned to multiple miRBase IDs; counts were split equally."
        )
    if stats["malformed_records"]:
        warnings.append(f"{stats['malformed_records']:.0f} malformed FASTQ records were skipped.")
    rows = [
        MirnaInputRow(raw_name=name, canonical_name=name, value=value)
        for name, value in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
        if value > 0
    ]
    return MirnaInputParseResult(rows=rows, warnings=warnings, input_format=input_format, source_label=source_label)


def open_sequence_text_path(path: Path) -> io.TextIOBase:
    if path.suffix.lower() == ".gz":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def detect_text_input_format(text: str, file_name: str = "") -> str:
    suffixes = "".join(Path(file_name).suffixes).lower()
    if suffixes.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return "fastq"
    if suffixes.endswith((".fasta", ".fa", ".fna", ".fasta.gz", ".fa.gz", ".fna.gz")):
        return "fasta"
    stripped = text.lstrip("\ufeff \n\r\t")
    if stripped.startswith(">"):
        return "fasta"
    lines = [line for line in stripped.splitlines()[:4]]
    if len(lines) >= 4 and lines[0].startswith("@") and lines[2].startswith("+"):
        return "fastq"
    return "table"


def parse_sequence_text(
    conn: sqlite3.Connection,
    text: str,
    file_name: str,
    input_format: str,
) -> MirnaInputParseResult:
    sequence_index = mirna_sequence_index(conn)
    handle = io.StringIO(text)
    if input_format == "fasta":
        counts, stats = parse_fasta_handle(handle, sequence_index)
    elif input_format == "fastq":
        counts, stats = parse_fastq_handle(handle, sequence_index)
    else:
        raise ValueError(f"Unsupported sequence input format: {input_format}")
    return summarize_sequence_parse(counts, stats, file_name or "pasted sequence input", input_format.upper())


def parse_sequence_path(conn: sqlite3.Connection, path: Path) -> MirnaInputParseResult:
    suffixes = "".join(path.suffixes).lower()
    if suffixes.endswith(".zip"):
        return parse_reads_zip_path(conn, path)
    input_format = detect_text_input_format("", path.name)
    if input_format not in {"fasta", "fastq"}:
        raise ValueError(f"Unsupported server file extension for miRNA reads: {path.name}")
    sequence_index = mirna_sequence_index(conn)
    with open_sequence_text_path(path) as handle:
        if input_format == "fasta":
            counts, stats = parse_fasta_handle(handle, sequence_index)
        else:
            counts, stats = parse_fastq_handle(handle, sequence_index)
    return summarize_sequence_parse(counts, stats, str(path), input_format.upper())


def archive_member_format(name: str) -> str | None:
    suffixes = "".join(Path(name).suffixes).lower()
    if suffixes.endswith((".fastq", ".fq")):
        return "fastq"
    if suffixes.endswith((".fa", ".fasta", ".fna", ".txt")):
        return "fasta"
    return None


def parse_reads_zip_archive(
    conn: sqlite3.Connection,
    archive: ZipFile,
    source_label: str,
    max_uncompressed_bytes: int = MAX_ARCHIVE_UNCOMPRESSED_BYTES,
) -> MirnaInputParseResult:
    sequence_index = mirna_sequence_index(conn)
    combined_counts: dict[str, float] = {}
    combined_stats: Counter = Counter()
    fasta_members = 0
    fastq_members = 0
    members = [info for info in archive.infolist() if not info.is_dir()]
    if len(members) > MAX_ARCHIVE_MEMBERS:
        raise ValueError(f"ZIP archive has too many members; maximum is {MAX_ARCHIVE_MEMBERS}.")
    declared_size = sum(info.file_size for info in members)
    if declared_size > max_uncompressed_bytes:
        raise ValueError("ZIP archive expands beyond the configured safety limit.")

    for info in members:
        input_format = archive_member_format(info.filename)
        if input_format is None:
            continue
        if info.flag_bits & 0x1:
            raise ValueError("Encrypted ZIP members are not supported.")
        if input_format == "fasta":
            fasta_members += 1
        else:
            fastq_members += 1
        with archive.open(info, "r") as raw:
            text_handle = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
            if input_format == "fasta":
                counts, stats = parse_fasta_handle(text_handle, sequence_index)
            else:
                counts, stats = parse_fastq_handle(text_handle, sequence_index)
        merge_sequence_counts(combined_counts, counts)
        combined_stats.update(stats)

    if fasta_members + fastq_members == 0:
        raise ValueError(f"No FASTA or FASTQ files were found inside {source_label}.")
    result = summarize_sequence_parse(combined_counts, combined_stats, source_label, "Reads ZIP")
    result.warnings.insert(
        0,
        f"ZIP conversion: streamed {fasta_members} FASTA and {fastq_members} FASTQ files from {source_label}.",
    )
    return result


def parse_reads_zip_path(conn: sqlite3.Connection, path: Path) -> MirnaInputParseResult:
    try:
        with ZipFile(path) as archive:
            return parse_reads_zip_archive(conn, archive, str(path))
    except BadZipFile as exc:
        raise ValueError(f"Invalid ZIP archive: {path.name}") from exc


def parse_reads_zip_bytes(conn: sqlite3.Connection, raw_bytes: bytes, file_name: str) -> MirnaInputParseResult:
    try:
        with ZipFile(io.BytesIO(raw_bytes)) as archive:
            return parse_reads_zip_archive(conn, archive, file_name, MAX_INLINE_DECOMPRESSED_BYTES)
    except BadZipFile as exc:
        raise ValueError(f"Invalid ZIP archive: {file_name}") from exc


def gzip_decompress_limited(raw_bytes: bytes) -> bytes:
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes), mode="rb") as handle:
        data = handle.read(MAX_INLINE_DECOMPRESSED_BYTES + 1)
    if len(data) > MAX_INLINE_DECOMPRESSED_BYTES:
        raise ValueError("Compressed inline input expands beyond the safety limit; use file upload streaming.")
    return data


def parse_mirna_path(
    conn: sqlite3.Connection,
    path: Path,
    source_label: str | None = None,
) -> MirnaInputParseResult:
    label = source_label or str(path)
    suffixes = "".join(path.suffixes).lower()
    if suffixes.endswith(".zip"):
        result = parse_reads_zip_path(conn, path)
        return MirnaInputParseResult(result.rows, result.warnings, result.input_format, label)

    input_format = detect_text_input_format("", path.name)
    if input_format in {"fasta", "fastq"}:
        try:
            result = parse_sequence_path(conn, path)
        except (gzip.BadGzipFile, EOFError) as exc:
            raise ValueError(f"Invalid or truncated gzip input: {label}") from exc
        return MirnaInputParseResult(result.rows, result.warnings, result.input_format, label)

    alias_map = read_alias_map(conn)
    with open_sequence_text_path(path) as handle:
        text = handle.read(MAX_INLINE_DECOMPRESSED_BYTES + 1)
    if len(text.encode("utf-8", errors="ignore")) > MAX_INLINE_DECOMPRESSED_BYTES:
        raise ValueError("Expression table expands beyond the configured safety limit.")
    rows, warnings = parse_mirna_table(text, alias_map)
    return MirnaInputParseResult(rows=rows, warnings=warnings, input_format="table", source_label=label)


def server_file_path_from_payload(payload: dict[str, Any]) -> Path | None:
    raw_path = str(payload.get("serverFilePath") or "").strip()
    if not raw_path:
        return None
    if os.environ.get("MIRAGE_ALLOW_SERVER_PATH") != "1":
        raise ValueError("Server-side file paths are disabled. Set MIRAGE_ALLOW_SERVER_PATH=1 for trusted local use.")
    root_text = os.environ.get("MIRAGE_INPUT_ROOTS") or str(Path.cwd())
    roots = [Path(item).expanduser().resolve() for item in root_text.split(os.pathsep) if item.strip()]
    target = Path(raw_path).expanduser().resolve()
    if not target.exists() or not target.is_file():
        raise ValueError("Server-side input file was not found.")
    if not any(target == root or root in target.parents for root in roots):
        raise ValueError("Server-side input file is outside MIRAGE_INPUT_ROOTS.")
    return target


def parse_mirna_payload(
    conn: sqlite3.Connection,
    payload: dict[str, Any],
    transient_input_path: Path | None = None,
    transient_source_label: str | None = None,
) -> MirnaInputParseResult:
    alias_map = read_alias_map(conn)
    if transient_input_path is not None:
        return parse_mirna_path(conn, transient_input_path, transient_source_label)

    demo_input = str(payload.get("demoInput") or "").strip()
    if demo_input:
        demo_path = DEMO_INPUTS.get(demo_input)
        if demo_path is None:
            raise ValueError("Unknown demo input.")
        if not demo_path.exists():
            raise ValueError("Demo FASTQ input was not found on the server.")
        return parse_mirna_path(conn, demo_path, demo_input)

    server_path = server_file_path_from_payload(payload)
    if server_path:
        return parse_mirna_path(conn, server_path)

    file_name = str(payload.get("fileName") or "").strip()
    if payload.get("fileContentBase64"):
        try:
            raw_bytes = base64.b64decode(str(payload["fileContentBase64"]), validate=True)
        except ValueError as exc:
            raise ValueError("fileContentBase64 is not valid base64.") from exc
        suffixes = "".join(Path(file_name).suffixes).lower()
        if suffixes.endswith(".zip"):
            return parse_reads_zip_bytes(conn, raw_bytes, file_name or "uploaded.zip")
        if suffixes.endswith(".gz"):
            try:
                raw_text = gzip_decompress_limited(raw_bytes).decode("utf-8", errors="replace")
            except (gzip.BadGzipFile, EOFError) as exc:
                raise ValueError("Uploaded gzip input is invalid or truncated.") from exc
        else:
            raw_text = raw_bytes.decode("utf-8", errors="replace")
        detected = detect_text_input_format(raw_text, file_name)
        if detected in {"fasta", "fastq"}:
            return parse_sequence_text(conn, raw_text, file_name, detected)
        rows, warnings = parse_mirna_table(raw_text, alias_map)
        return MirnaInputParseResult(rows=rows, warnings=warnings, input_format="table", source_label=file_name)

    file_text = str(payload.get("fileText") or payload.get("pastedText") or "")
    detected = detect_text_input_format(file_text, file_name)
    if detected in {"fasta", "fastq"}:
        return parse_sequence_text(conn, file_text, file_name, detected)
    rows, warnings = parse_mirna_table(file_text, alias_map)
    return MirnaInputParseResult(rows=rows, warnings=warnings, input_format="table", source_label=file_name or "text input")


def validate_job_id(job_id: str) -> str:
    if not JOB_ID_RE.fullmatch(job_id):
        raise ValueError("Invalid jobId.")
    return job_id


def is_safe_result_filename(filename: str) -> bool:
    return bool(RESULT_FILENAME_RE.fullmatch(filename)) and ".." not in filename


def csv_safe_value(value: Any) -> Any:
    if not isinstance(value, str):
        return value
    if value.startswith(CSV_FORMULA_PREFIXES):
        return f"'{value}"
    return value


def csv_safe_row(row: dict[str, Any]) -> dict[str, Any]:
    return {key: csv_safe_value(value) for key, value in row.items()}


def largest_remainder_counts(
    weights: dict[str, float],
    total_molecules: int,
    *,
    min_positive: bool = False,
) -> dict[str, int]:
    positive = {name: value for name, value in weights.items() if value > 0}
    if not positive or total_molecules <= 0:
        return {}

    weight_sum = sum(positive.values())
    minimum = 1 if min_positive and total_molecules >= len(positive) else 0
    distributable = total_molecules - (minimum * len(positive))
    exact = {name: value / weight_sum * distributable for name, value in positive.items()}
    counts = {name: minimum + int(math.floor(amount)) for name, amount in exact.items()}

    delta = total_molecules - sum(counts.values())
    remainders = sorted(
        positive,
        key=lambda name: (exact[name] - math.floor(exact[name]), positive[name], name),
        reverse=True,
    )
    if delta > 0:
        for name in remainders[:delta]:
            counts[name] += 1
    if sum(counts.values()) != total_molecules:
        raise ValueError("Virtual molecule allocation did not preserve the requested total.")
    return {name: count for name, count in counts.items() if count > 0}


def ranked_molecule_stream(counts: dict[str, int], seed: int) -> list[str]:
    rng = random.Random(seed)
    tie_break = {name: rng.random() for name in counts}
    heap: list[tuple[int, int, float, str, int]] = []
    for name, count in counts.items():
        if count > 0:
            heapq.heappush(heap, (-count, -count, tie_break[name], name, count))

    ranked: list[str] = []
    while heap:
        neg_remaining, neg_total, tie, name, total = heapq.heappop(heap)
        remaining = -neg_remaining
        ranked.append(name)
        remaining -= 1
        if remaining > 0:
            heapq.heappush(heap, (-remaining, neg_total, tie, name, total))
    return ranked


def stable_seed(*parts: Any) -> int:
    digest = hashlib.sha256("|".join(str(part) for part in parts).encode("utf-8")).hexdigest()
    return int(digest[:12], 16)


def parse_fraction(value: Any, default: float = 0.5) -> float:
    if value is None or value == "":
        return default
    parsed = float(value)
    if parsed > 1:
        parsed = parsed / 100.0
    if not 0 < parsed <= 1:
        raise ValueError("activeMirnaFraction must be > 0 and <= 1.")
    return parsed


def active_mirna_stream(mirna_stream: list[str], active_fraction: float) -> list[str]:
    if not mirna_stream:
        return []
    active_size = max(1, int(math.ceil(len(mirna_stream) * active_fraction)))
    return mirna_stream[:active_size]


def get_profile(
    conn: sqlite3.Connection,
    tissue_code: str,
    condition: str,
) -> sqlite3.Row | None:
    return conn.execute(
        """
        SELECT profile_id, tissue_code, condition, source_name, source_url, molecule_total, gene_count
        FROM expression_profile
        WHERE tissue_code = ? AND condition = ?
        """,
        (tissue_code, condition),
    ).fetchone()


def load_mrna_profile(
    conn: sqlite3.Connection,
    profile_id: int,
    total_molecules: int,
) -> tuple[dict[str, dict[str, float | int]], dict[str, int]]:
    rows = conn.execute(
        """
        SELECT gene_symbol, tpm, virtual_count, expression_rank
        FROM mrna_expression
        WHERE profile_id = ? AND tpm > 0
        """,
        (profile_id,),
    ).fetchall()
    if not rows:
        raise ValueError("Selected tissue profile has no mRNA expression rows.")

    weights = {row["gene_symbol"]: float(row["tpm"]) for row in rows}
    return build_mrna_profile_from_weights(weights, total_molecules)


def build_mrna_profile_from_weights(
    weights: dict[str, float],
    total_molecules: int,
) -> tuple[dict[str, dict[str, float | int]], dict[str, int]]:
    if not weights:
        raise ValueError("Selected tissue profile has no mRNA expression rows.")
    counts = largest_remainder_counts(weights, total_molecules, min_positive=False)
    ordered = sorted(
        counts,
        key=lambda gene: (-counts[gene], -weights[gene], gene),
    )
    ranks = {gene: idx + 1 for idx, gene in enumerate(ordered)}
    profile = {
        gene: {
            "original_tpm": weights[gene],
            "virtual_count": counts.get(gene, 0),
            "remaining": counts.get(gene, 0),
            "matched": 0,
        }
        for gene in weights
        if weights[gene] > 0
    }
    return profile, ranks


def calculate_matched_expression_rows(
    mrna_profile: dict[str, dict[str, float | int]],
) -> tuple[list[dict[str, Any]], dict[str, float]]:
    original_tpm_total = sum(float(state["original_tpm"]) for state in mrna_profile.values())
    original_virtual_total = sum(int(state["virtual_count"]) for state in mrna_profile.values())
    if original_tpm_total <= 0 or original_virtual_total <= 0:
        raise ValueError("The mRNA background has no positive expression units.")

    matched_units_by_gene: dict[str, float] = {}
    baseline_units_by_gene: dict[str, float] = {}
    for gene, state in mrna_profile.items():
        baseline_units = float(state["original_tpm"]) / original_tpm_total * original_virtual_total
        matched_units = baseline_units - (0.2 * int(state["matched"]))
        if matched_units < -1e-9:
            raise ValueError(f"Matching depleted more mRNA units than available for {gene}.")
        baseline_units_by_gene[gene] = baseline_units
        matched_units_by_gene[gene] = max(0.0, matched_units)

    matched_virtual_total = sum(matched_units_by_gene.values())
    if matched_virtual_total <= 0:
        raise ValueError("All virtual mRNA molecules were depleted; matched-state TPM cannot be calculated.")

    rows: list[dict[str, Any]] = []
    for gene, state in sorted(
        mrna_profile.items(),
        key=lambda item: (-float(item[1]["original_tpm"]), item[0]),
    ):
        virtual_count = int(state["virtual_count"])
        matched = int(state["matched"])
        rows.append(
            {
                "Gene_Symbol": gene,
                "original_tpm": float(state["original_tpm"]),
                "matched_state_tpm": matched_units_by_gene[gene] / matched_virtual_total * original_tpm_total,
                "baseline_molecule_units": baseline_units_by_gene[gene],
                "matched_molecule_units": matched_units_by_gene[gene],
                "virtual_count": virtual_count,
                "matched_molecules": matched,
                "matched_fraction": matched / virtual_count if virtual_count else 0.0,
            }
        )
    return rows, {
        "originalTpmTotal": original_tpm_total,
        "originalVirtualMrnaMolecules": float(original_virtual_total),
        "matchedVirtualMrnaMolecules": matched_virtual_total,
    }


def release_matching_effect(
    expression_rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, float]]:
    original_tpm_total = sum(float(row["original_tpm"]) for row in expression_rows)
    released_units_by_gene = {
        str(row["Gene_Symbol"]): float(row["matched_molecule_units"]) + (0.2 * int(row["matched_molecules"]))
        for row in expression_rows
    }
    released_total = sum(released_units_by_gene.values())
    if released_total <= 0:
        raise ValueError("Released mRNA units are empty; deltaData#1 cannot be calculated.")

    delta_rows: list[dict[str, Any]] = []
    absolute_differences: list[float] = []
    for row in expression_rows:
        gene = str(row["Gene_Symbol"])
        original_tpm = float(row["original_tpm"])
        delta_tpm = released_units_by_gene[gene] / released_total * original_tpm_total
        absolute_difference = abs(delta_tpm - original_tpm)
        absolute_differences.append(absolute_difference)
        delta_rows.append(
            {
                "Gene_Symbol": gene,
                "deltaData1_tpm": round(delta_tpm, 8),
                "original_tpm": round(original_tpm, 8),
                "absolute_tpm_difference": round(absolute_difference, 12),
                "released_molecule_units": round(released_units_by_gene[gene], 12),
                "baseline_molecule_units": round(float(row["baseline_molecule_units"]), 12),
                "virtual_count": int(row["virtual_count"]),
                "matched_molecules": int(row["matched_molecules"]),
            }
        )
    return delta_rows, {
        "deltaData1TpmTotal": sum(float(row["deltaData1_tpm"]) for row in delta_rows),
        "deltaData1MaxAbsTpmDifference": max(absolute_differences, default=0.0),
        "deltaData1MeanAbsTpmDifference": (
            sum(absolute_differences) / len(absolute_differences) if absolute_differences else 0.0
        ),
        "releasedVirtualMrnaMolecules": released_total,
    }


def target_families_for_mirna(
    conn: sqlite3.Connection,
    canonical_name: str,
    include_fallback: bool = False,
) -> list[str]:
    rows = conn.execute(
        """
        SELECT targetscan_family
        FROM targetscan_family_member
        WHERE canonical_name = ?
        ORDER BY targetscan_family
        """,
        (canonical_name,),
    ).fetchall()
    families = [row["targetscan_family"] for row in rows]
    # Canonical names are TargetScan's own MiRBase IDs, so family lookup must be
    # direct.  Sequence/name fallbacks can silently attach a miRNA to a wrong
    # family and would defeat the integrity check performed during import.
    _ = include_fallback  # retained for API compatibility with older callers
    return families


def load_candidates(
    conn: sqlite3.Connection,
    canonical_name: str,
    gene_ranks: dict[str, int],
) -> list[TargetCandidate]:
    families = target_families_for_mirna(conn, canonical_name)
    if not families:
        return []
    placeholders = ",".join("?" for _ in families)
    rows = conn.execute(
        f"""
        SELECT targetscan_family, gene_symbol, context_score, context_score_percentile,
               weighted_context_score, weighted_context_score_percentile
        FROM target_prediction
        WHERE targetscan_family IN ({placeholders})
        """,
        families,
    ).fetchall()

    ranked_rows = []
    for row in rows:
        gene = row["gene_symbol"]
        if gene not in gene_ranks:
            continue
        weighted = row["weighted_context_score"]
        context = row["context_score"]
        percentile = row["weighted_context_score_percentile"]
        ranked_rows.append(
            (
                gene_ranks[gene],
                weighted if weighted is not None else context if context is not None else 0.0,
                -(percentile if percentile is not None else row["context_score_percentile"] or 0.0),
                gene,
                row,
            )
        )
    ranked_rows.sort()

    candidates: list[TargetCandidate] = []
    for idx, (_, _, _, gene, row) in enumerate(ranked_rows, start=1):
        candidates.append(
            TargetCandidate(
                gene_symbol=gene,
                targetscan_family=row["targetscan_family"],
                context_score=row["context_score"],
                context_score_percentile=row["context_score_percentile"],
                weighted_context_score=row["weighted_context_score"],
                weighted_context_score_percentile=row["weighted_context_score_percentile"],
                prediction_rank=idx,
            )
        )
    return candidates


def target_strength(candidate: TargetCandidate) -> float:
    score = candidate.weighted_context_score
    if score is None:
        score = candidate.context_score
    return -(score if score is not None else 0.0)


def target_percentile(candidate: TargetCandidate) -> float:
    percentile = candidate.weighted_context_score_percentile
    if percentile is None:
        percentile = candidate.context_score_percentile
    return percentile if percentile is not None else 0.0


def gene_acceptance_quality(
    candidate: TargetCandidate,
    canonical_name: str,
    mirna_rank: int,
    mirna_weight: float,
) -> tuple[float, float, float, int, int]:
    return (
        target_strength(candidate),
        target_percentile(candidate),
        mirna_weight,
        -mirna_rank,
        -stable_seed("accept", candidate.gene_symbol, canonical_name, mirna_rank),
    )


def match_row(rank: int, canonical: str, selected: TargetCandidate, gene_ranks: dict[str, int]) -> dict[str, Any]:
    # Raw TargetScan context++ values remain in the operator's local reference
    # database. Public result downloads expose only the family used and the
    # candidate rank derived by MiRAGE, avoiding score-dataset redistribution.
    return {
        "miRNA_rank": rank,
        "miRNA": canonical,
        "Gene_Symbol": selected.gene_symbol,
        "mRNA_expression_rank": gene_ranks[selected.gene_symbol],
        "TargetScan_family": selected.targetscan_family,
        "TargetScan_candidate_rank": selected.prediction_rank,
    }


def run_greedy_matching(
    conn: sqlite3.Connection,
    mirna_stream: list[str],
    mrna_profile: dict[str, dict[str, float | int]],
    gene_ranks: dict[str, int],
) -> tuple[list[dict[str, Any]], set[str], dict[str, Any]]:
    candidate_cache: dict[str, list[TargetCandidate]] = {}
    match_rows: list[dict[str, Any]] = []
    no_target_mirnas: set[str] = set()

    for rank, canonical in enumerate(mirna_stream, start=1):
        if canonical not in candidate_cache:
            candidate_cache[canonical] = load_candidates(conn, canonical, gene_ranks)
            if not candidate_cache[canonical]:
                no_target_mirnas.add(canonical)
        candidates = candidate_cache[canonical]
        selected: TargetCandidate | None = None
        for candidate in candidates:
            state = mrna_profile.get(candidate.gene_symbol)
            if state and int(state["remaining"]) > 0:
                selected = candidate
                break
        if selected is None:
            continue

        state = mrna_profile[selected.gene_symbol]
        state["remaining"] = int(state["remaining"]) - 1
        state["matched"] = int(state["matched"]) + 1
        match_rows.append(match_row(rank, canonical, selected, gene_ranks))

    diagnostics = {
        "matching_mode": "greedy",
        "proposals": len(match_rows),
        "rejections": 0,
        "unmatched_mirna_molecules": len(mirna_stream) - len(match_rows),
        "blocking_pairs_checked": "not_applicable",
        "blocking_pairs": "not_applicable",
    }
    return match_rows, no_target_mirnas, diagnostics


def count_blocking_pairs(
    applicants: list[dict[str, Any]],
    applicant_match: dict[int, TargetCandidate],
    candidate_cache: dict[str, list[TargetCandidate]],
    accepted_by_gene: dict[str, list[tuple[tuple[float, float, float, int, int], int, TargetCandidate]]],
    mrna_profile: dict[str, dict[str, float | int]],
    mirna_weights: dict[str, float],
    *,
    limit: int = 1000000,
) -> tuple[int, int]:
    checked = 0
    blocking = 0
    for applicant in applicants:
        applicant_id = int(applicant["id"])
        canonical = str(applicant["canonical"])
        rank = int(applicant["rank"])
        current = applicant_match.get(applicant_id)
        candidates = candidate_cache.get(canonical, [])
        for candidate in candidates:
            if checked >= limit:
                return checked, blocking
            if current and candidate.gene_symbol == current.gene_symbol:
                break
            checked += 1
            state = mrna_profile.get(candidate.gene_symbol)
            if not state:
                continue
            capacity = int(state["virtual_count"])
            heap = accepted_by_gene.get(candidate.gene_symbol, [])
            quality = gene_acceptance_quality(candidate, canonical, rank, mirna_weights.get(canonical, 0.0))
            if len(heap) < capacity or (heap and quality > heap[0][0]):
                blocking += 1
    return checked, blocking


def run_stable_da_matching(
    conn: sqlite3.Connection,
    mirna_stream: list[str],
    mirna_weights: dict[str, float],
    mrna_profile: dict[str, dict[str, float | int]],
    gene_ranks: dict[str, int],
) -> tuple[list[dict[str, Any]], set[str], dict[str, Any]]:
    candidate_cache: dict[str, list[TargetCandidate]] = {}
    no_target_mirnas: set[str] = set()
    applicants = [
        {"id": idx, "rank": idx + 1, "canonical": canonical}
        for idx, canonical in enumerate(mirna_stream)
    ]
    next_choice = [0 for _ in applicants]
    unmatched = deque(range(len(applicants)))
    applicant_match: dict[int, TargetCandidate] = {}
    accepted_by_gene: dict[str, list[tuple[tuple[float, float, float, int, int], int, TargetCandidate]]] = {}
    proposals = 0
    rejections = 0

    while unmatched:
        applicant_id = unmatched.popleft()
        applicant = applicants[applicant_id]
        canonical = str(applicant["canonical"])
        if canonical not in candidate_cache:
            candidate_cache[canonical] = load_candidates(conn, canonical, gene_ranks)
            if not candidate_cache[canonical]:
                no_target_mirnas.add(canonical)

        candidates = candidate_cache[canonical]
        accepted = False
        while next_choice[applicant_id] < len(candidates):
            candidate = candidates[next_choice[applicant_id]]
            next_choice[applicant_id] += 1
            proposals += 1
            state = mrna_profile.get(candidate.gene_symbol)
            if not state:
                continue
            capacity = int(state["virtual_count"])
            if capacity <= 0:
                continue

            quality = gene_acceptance_quality(
                candidate,
                canonical,
                int(applicant["rank"]),
                mirna_weights.get(canonical, 0.0),
            )
            heap = accepted_by_gene.setdefault(candidate.gene_symbol, [])
            if len(heap) < capacity:
                heapq.heappush(heap, (quality, applicant_id, candidate))
                applicant_match[applicant_id] = candidate
                accepted = True
                break

            worst_quality, rejected_applicant_id, rejected_candidate = heap[0]
            if quality > worst_quality:
                heapq.heapreplace(heap, (quality, applicant_id, candidate))
                applicant_match[applicant_id] = candidate
                applicant_match.pop(rejected_applicant_id, None)
                rejections += 1
                if next_choice[rejected_applicant_id] < len(candidate_cache[str(applicants[rejected_applicant_id]["canonical"])]):
                    unmatched.append(rejected_applicant_id)
                accepted = True
                break
            rejections += 1

        if not accepted:
            applicant_match.pop(applicant_id, None)

    for state in mrna_profile.values():
        state["matched"] = 0
        state["remaining"] = int(state["virtual_count"])

    match_rows: list[dict[str, Any]] = []
    for applicant_id, selected in sorted(
        applicant_match.items(),
        key=lambda item: int(applicants[item[0]]["rank"]),
    ):
        applicant = applicants[applicant_id]
        canonical = str(applicant["canonical"])
        rank = int(applicant["rank"])
        state = mrna_profile[selected.gene_symbol]
        state["matched"] = int(state["matched"]) + 1
        state["remaining"] = int(state["remaining"]) - 1
        match_rows.append(match_row(rank, canonical, selected, gene_ranks))

    blocking_checked, blocking_pairs = count_blocking_pairs(
        applicants,
        applicant_match,
        candidate_cache,
        accepted_by_gene,
        mrna_profile,
        mirna_weights,
    )
    saturated_genes = sum(
        1
        for gene, state in mrna_profile.items()
        if int(state["matched"]) > 0 and int(state["remaining"]) <= 0
    )
    diagnostics = {
        "matching_mode": "stable_da",
        "proposals": proposals,
        "rejections": rejections,
        "unmatched_mirna_molecules": len(mirna_stream) - len(match_rows),
        "blocking_pairs_checked": blocking_checked,
        "blocking_pairs": blocking_pairs,
        "saturated_genes": saturated_genes,
    }
    return match_rows, no_target_mirnas, diagnostics


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(csv_safe_row(row) for row in rows)


def safe_slug(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    return slug.strip("_")[:80] or "item"


def expression_map(rows: list[dict[str, Any]], column: str = "matched_state_tpm") -> dict[str, float]:
    return {str(row["Gene_Symbol"]): float(row[column]) for row in rows}


def compare_expression_profiles(
    reference: dict[str, float],
    variant: dict[str, float],
    comparison: str,
    thresholds: tuple[float, ...] = (1.5, 2.0),
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    genes = sorted(set(reference) | set(variant))
    for gene in genes:
        ref = float(reference.get(gene, 0.0))
        val = float(variant.get(gene, 0.0))
        if ref == 0 and val == 0:
            continue
        if ref == 0:
            fold = math.inf
            direction = "up"
        elif val == 0:
            fold = math.inf
            direction = "down"
        elif val >= ref:
            fold = val / ref
            direction = "up"
        else:
            fold = ref / val
            direction = "down"
        for threshold in thresholds:
            if fold >= threshold:
                rows.append(
                    {
                        "comparison": comparison,
                        "threshold": threshold,
                        "Gene_Symbol": gene,
                        "reference_tpm": round(ref, 8),
                        "variant_tpm": round(val, 8),
                        "direction": direction,
                        "fold_change": round(fold, 8) if math.isfinite(fold) else "inf",
                    }
                )
    rows.sort(key=lambda row: (row["comparison"], float(row["threshold"]), row["Gene_Symbol"]))
    return rows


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
    seed: int,
    baseline_tpm: dict[str, float] | None = None,
) -> dict[str, Any]:
    if input_type == "ngs":
        observed_total = sum(value for value in mirna_weights.values() if value > 0)
        total_molecules = int(observed_total) if observed_total <= max_mirna_molecules else max_mirna_molecules
        total_molecules = max(1, total_molecules)
    else:
        total_molecules = max_mirna_molecules

    mirna_counts = largest_remainder_counts(mirna_weights, total_molecules, min_positive=True)
    mirna_stream = ranked_molecule_stream(mirna_counts, seed)
    active_stream = active_mirna_stream(mirna_stream, active_mirna_fraction)
    active_counts = Counter(active_stream)
    if baseline_tpm is None:
        mrna_profile, gene_ranks = load_mrna_profile(conn, profile_id, max_mrna_molecules)
    else:
        mrna_profile, gene_ranks = build_mrna_profile_from_weights(baseline_tpm, max_mrna_molecules)

    if matching_mode == "stable_da":
        match_rows, no_target_mirnas, matching_diagnostics = run_stable_da_matching(
            conn,
            active_stream,
            mirna_weights,
            mrna_profile,
            gene_ranks,
        )
    else:
        match_rows, no_target_mirnas, matching_diagnostics = run_greedy_matching(
            conn,
            active_stream,
            mrna_profile,
            gene_ranks,
        )

    warnings: list[str] = []
    if no_target_mirnas:
        warnings.append(
            "No TargetScan candidates were available for: "
            + ", ".join(sorted(no_target_mirnas)[:20])
            + (" ..." if len(no_target_mirnas) > 20 else "")
        )

    expression_rows, expression_summary = calculate_matched_expression_rows(mrna_profile)

    normalized_rows = [
        {
            "miRNA": mirna,
            "input_expression": mirna_weights[mirna],
            "virtual_molecules": mirna_counts.get(mirna, 0),
            "active_virtual_molecules": active_counts.get(mirna, 0),
        }
        for mirna in sorted(mirna_weights, key=lambda item: (-mirna_weights[item], item))
    ]

    return {
        "warnings": warnings,
        "mirna_counts": mirna_counts,
        "match_rows": match_rows,
        "expression_rows": expression_rows,
        "normalized_rows": normalized_rows,
        "matching_diagnostics": matching_diagnostics,
        "delta_rnaome": expression_map(expression_rows),
        "summary": {
            "mirnaVirtualMolecules": sum(mirna_counts.values()),
            "activeMirnaFraction": active_mirna_fraction,
            "activeMirnaMolecules": len(active_stream),
            "referenceGenes": len(mrna_profile),
            "mrnaVirtualMolecules": max_mrna_molecules,
            "matchedPairs": len(match_rows),
            "genesWithMatches": sum(1 for state in mrna_profile.values() if int(state["matched"]) > 0),
            "originalTpmTotal": round(expression_summary["originalTpmTotal"], 8),
            "originalVirtualMrnaMolecules": int(expression_summary["originalVirtualMrnaMolecules"]),
            "correctedVirtualMrnaMolecules": round(expression_summary["matchedVirtualMrnaMolecules"], 8),
        },
    }


def state_file(results_root: Path, job_id: str) -> Path:
    validate_job_id(job_id)
    return results_root / job_id / "analysis_state.json"


def load_analysis_state(results_root: Path, job_id: str) -> dict[str, Any]:
    path = state_file(results_root, job_id)
    if not path.exists():
        raise ValueError("Base analysis state was not found. Run the basic analysis first.")
    return json.loads(path.read_text(encoding="utf-8"))


def write_analysis_state(results_root: Path, job_id: str, state: dict[str, Any]) -> None:
    path = state_file(results_root, job_id)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(state, ensure_ascii=False, indent=2), encoding="utf-8")


def canonical_from_payload(conn: sqlite3.Connection, raw_name: str) -> str:
    alias_map = read_alias_map(conn)
    canonicals, matched = normalize_mirna_names(raw_name, alias_map)
    if len(canonicals) > 1:
        raise ValueError(
            f"miRNA name is ambiguous across multiple miRBase IDs: {raw_name}. "
            "Select an explicit hsa-miRBase ID."
        )
    canonical = canonicals[0]
    if not matched:
        row = conn.execute(
            "SELECT canonical_name FROM mirna_catalog WHERE canonical_name = ?",
            (canonical,),
        ).fetchone()
        if row is None:
            raise ValueError(f"miRNA is not registered in the miRBase map: {raw_name}")
    return canonical


def min_positive_expression(weights: dict[str, float]) -> float:
    positives = [value for value in weights.values() if value > 0]
    return min(positives) if positives else 1.0


def is_targetscan_registered(conn: sqlite3.Connection, canonical_name: str) -> bool:
    row = conn.execute(
        """
        SELECT 1
        FROM targetscan_family_member m
        JOIN target_prediction p ON p.targetscan_family = m.targetscan_family
        WHERE m.canonical_name = ?
        LIMIT 1
        """,
        (canonical_name,),
    ).fetchone()
    return row is not None


def require_current_mirna_naming(state: dict[str, Any]) -> None:
    if state.get("mirnaNamingScheme") != MIRNA_NAMING_SCHEME:
        raise ValueError(
            "This base analysis uses the legacy MirGeneDB naming scheme. "
            "Run the basic analysis again to create a miRBase-compatible job."
        )


def run_analysis(
    db_path: Path,
    payload: dict[str, Any],
    results_root: Path,
    *,
    transient_input_path: Path | None = None,
    transient_source_label: str | None = None,
    input_digest: str | None = None,
) -> dict[str, Any]:
    tissue_code = str(payload.get("tissue") or "").strip()
    condition = str(payload.get("condition") or "").strip()
    input_type = str(payload.get("inputType") or "ngs").strip()
    file_text = str(payload.get("fileText") or payload.get("pastedText") or "")
    file_name = str(payload.get("fileName") or payload.get("serverFilePath") or "")
    demo_input = str(payload.get("demoInput") or "").strip()
    options = payload.get("options") or {}

    if demo_input == DEMO_HCT116_FASTQ:
        if os.environ.get("MIRAGE_ENABLE_HCT116_DEMO") != "1":
            raise ValueError(
                "The HCT116 SRA demo is disabled. Set MIRAGE_ENABLE_HCT116_DEMO=1 "
                "only after verifying its provenance and terms."
            )
        tissue_code = "colon"
        condition = "cancer"
        input_type = "ngs"
        file_name = demo_input

    if not demo_input and payload.get("dataUseAcknowledged") is not True:
        raise ValueError(
            "Confirm that you are authorized to analyze the input and that it contains no "
            "prohibited patient-identifiable, controlled-access, or confidential data."
        )

    if condition not in {"normal", "cancer"}:
        raise ValueError("Condition must be 'normal' or 'cancer'.")
    if input_type not in {"ngs", "microarray"}:
        raise ValueError("inputType must be 'ngs' or 'microarray'.")
    if not tissue_code:
        raise ValueError("Tissue is required.")

    max_mirna_molecules = int(options.get("maxMirnaMolecules") or 10000)
    max_mrna_molecules = int(options.get("maxMrnaMolecules") or 100000)
    active_mirna_fraction = parse_fraction(options.get("activeMirnaFraction"), 0.5)
    matching_mode = str(options.get("matchingMode") or payload.get("matchingMode") or "stable_da").strip()
    if matching_mode not in {"stable_da", "greedy"}:
        raise ValueError("matchingMode must be 'stable_da' or 'greedy'.")
    if max_mirna_molecules < 100:
        raise ValueError("maxMirnaMolecules must be at least 100.")
    if max_mirna_molecules > MAX_MIRNA_MOLECULES:
        raise ValueError(f"maxMirnaMolecules must be <= {MAX_MIRNA_MOLECULES}.")
    if max_mrna_molecules < 1000:
        raise ValueError("maxMrnaMolecules must be at least 1000.")
    if max_mrna_molecules > MAX_MRNA_MOLECULES:
        raise ValueError(f"maxMrnaMolecules must be <= {MAX_MRNA_MOLECULES}.")

    requested_seed = options.get("randomSeed")
    if requested_seed not in {None, ""}:
        seed = int(requested_seed)
    else:
        seed_material = input_digest or file_text[:200] or file_name
        seed = stable_seed(tissue_code, condition, input_type, seed_material, file_name) % (MAX_RANDOM_SEED + 1)
    if seed < 0 or seed > MAX_RANDOM_SEED:
        raise ValueError(f"randomSeed must be between 0 and {MAX_RANDOM_SEED}.")
    job_id = uuid.uuid4().hex
    result_dir = results_root / job_id

    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        profile = get_profile(conn, tissue_code, condition)
        if profile is None:
            raise ValueError(
                f"No mRNA expression profile is loaded for {tissue_code}/{condition}. "
                "Import HPA/GTEx/TCGA expression data before running production analysis."
            )

        input_parse = parse_mirna_payload(
            conn,
            payload,
            transient_input_path=transient_input_path,
            transient_source_label=transient_source_label,
        )
        parsed_rows = input_parse.rows
        warnings = input_parse.warnings

        mirna_weights: dict[str, float] = {}
        for row in parsed_rows:
            mirna_weights[row.canonical_name] = mirna_weights.get(row.canonical_name, 0.0) + row.value

        if input_type == "ngs":
            observed_total = sum(mirna_weights.values())
            total_molecules = int(observed_total) if observed_total <= max_mirna_molecules else max_mirna_molecules
            total_molecules = max(1, total_molecules)
        else:
            total_molecules = max_mirna_molecules

        mirna_counts = largest_remainder_counts(mirna_weights, total_molecules, min_positive=True)
        mirna_stream = ranked_molecule_stream(mirna_counts, seed)
        active_stream = active_mirna_stream(mirna_stream, active_mirna_fraction)
        active_counts = Counter(active_stream)
        mrna_profile, gene_ranks = load_mrna_profile(conn, int(profile["profile_id"]), max_mrna_molecules)

        if matching_mode == "stable_da":
            match_rows, no_target_mirnas, matching_diagnostics = run_stable_da_matching(
                conn,
                active_stream,
                mirna_weights,
                mrna_profile,
                gene_ranks,
            )
        else:
            match_rows, no_target_mirnas, matching_diagnostics = run_greedy_matching(
                conn,
                active_stream,
                mrna_profile,
                gene_ranks,
            )

        if no_target_mirnas:
            warnings.append(
                "No TargetScan candidates were available for: "
                + ", ".join(sorted(no_target_mirnas)[:20])
                + (" ..." if len(no_target_mirnas) > 20 else "")
            )

        expression_rows, expression_summary = calculate_matched_expression_rows(mrna_profile)
        delta_data_1_rows, restoration_summary = release_matching_effect(expression_rows)
        matched_output_rows = [
            {
                "Gene_Symbol": row["Gene_Symbol"],
                "matched_state_tpm": round(float(row["matched_state_tpm"]), 8),
                "baseline_molecule_units": round(float(row["baseline_molecule_units"]), 12),
                "matched_molecule_units": round(float(row["matched_molecule_units"]), 12),
                "virtual_count": int(row["virtual_count"]),
                "matched_molecules": int(row["matched_molecules"]),
                "matched_fraction": round(float(row["matched_fraction"]), 8),
            }
            for row in expression_rows
        ]

        normalized_rows = [
            {
                "miRNA": mirna,
                "input_expression": mirna_weights[mirna],
                "virtual_molecules": mirna_counts.get(mirna, 0),
                "active_virtual_molecules": active_counts.get(mirna, 0),
            }
            for mirna in sorted(mirna_weights, key=lambda item: (-mirna_weights[item], item))
        ]

        write_csv(
            result_dir / "corrected_expression.csv",
            [
                "Gene_Symbol",
                "matched_state_tpm",
                "baseline_molecule_units",
                "matched_molecule_units",
                "virtual_count",
                "matched_molecules",
                "matched_fraction",
            ],
            matched_output_rows,
        )
        write_csv(
            result_dir / "delta_data_1.csv",
            [
                "Gene_Symbol",
                "deltaData1_tpm",
                "original_tpm",
                "absolute_tpm_difference",
                "released_molecule_units",
                "baseline_molecule_units",
                "virtual_count",
                "matched_molecules",
            ],
            delta_data_1_rows,
        )
        write_csv(
            result_dir / "match_pairs.csv",
            [
                "miRNA_rank",
                "miRNA",
                "Gene_Symbol",
                "mRNA_expression_rank",
                "TargetScan_family",
                "TargetScan_candidate_rank",
            ],
            match_rows,
        )
        write_csv(
            result_dir / "normalized_mirna.csv",
            ["miRNA", "input_expression", "virtual_molecules", "active_virtual_molecules"],
            normalized_rows,
        )
        write_csv(
            result_dir / "matching_diagnostics.csv",
            [
                "matching_mode",
                "proposals",
                "rejections",
                "unmatched_mirna_molecules",
                "blocking_pairs_checked",
                "blocking_pairs",
                "saturated_genes",
            ],
            [
                {
                    "matching_mode": matching_diagnostics.get("matching_mode"),
                    "proposals": matching_diagnostics.get("proposals"),
                    "rejections": matching_diagnostics.get("rejections"),
                    "unmatched_mirna_molecules": matching_diagnostics.get("unmatched_mirna_molecules"),
                    "blocking_pairs_checked": matching_diagnostics.get("blocking_pairs_checked"),
                    "blocking_pairs": matching_diagnostics.get("blocking_pairs"),
                    "saturated_genes": matching_diagnostics.get("saturated_genes", 0),
                }
            ],
        )

        target_sources = {
            str(row[0])
            for row in conn.execute("SELECT DISTINCT source FROM target_prediction")
        }
        synthetic_demo = target_sources == {"demo"} and str(profile["source_name"]).startswith("demo ")
        if synthetic_demo:
            attribution_rows = [
                {
                    "provider": "MiRAGE",
                    "dataset": "Synthetic demonstration fixture",
                    "role": "Non-biological local workflow demonstration",
                    "source_url": "",
                    "terms_or_citation_url": "",
                    "licence_scope": (
                        "Synthetic identifiers, sequences, scores, and expression values; "
                        "no TargetScan, HPA, TCGA, miRBase, or MirGeneDB records"
                    ),
                }
            ]
        else:
            attribution_rows = [
                {
                    "provider": "TargetScan",
                    "dataset": "TargetScanHuman 8.0 default predictions",
                    "role": "miRNA family membership, target eligibility, and context++ scoring",
                    "source_url": "https://www.targetscan.org/vert_80/",
                    "terms_or_citation_url": "https://www.targetscan.org/faqs.Release_8.html",
                    "licence_scope": (
                        "Research use with citation per TargetScan FAQ; "
                        "not covered by the MiRAGE MIT License"
                    ),
                },
                {
                    "provider": "Human Protein Atlas",
                    "dataset": str(profile["source_name"]),
                    "role": "Tissue-specific mRNA expression profile",
                    "source_url": str(
                        profile["source_url"] or "https://www.proteinatlas.org/about/download"
                    ),
                    "terms_or_citation_url": "https://www.proteinatlas.org/about/licence",
                    "licence_scope": (
                        "HPA copyrightable database content is CC BY 4.0; "
                        "incorporated third-party terms may also apply"
                    ),
                },
                {
                    "provider": "miRBase",
                    "dataset": "miRNA identifiers represented in TargetScanHuman 8.0",
                    "role": "Canonical miRNA nomenclature",
                    "source_url": "https://www.mirbase.org/",
                    "terms_or_citation_url": "https://www.mirbase.org/download/CURRENT/LICENSE/",
                    "licence_scope": "Public domain per miRBase LICENSE",
                },
            ]
        legacy_count = conn.execute("SELECT COUNT(*) FROM mirna_legacy_name_map").fetchone()[0]
        if legacy_count and not synthetic_demo:
            attribution_rows.append(
                {
                    "provider": "MirGeneDB",
                    "dataset": "MirGeneDB 3.0 human mature miRNA compatibility map",
                    "role": "Legacy input-name and sequence compatibility",
                    "source_url": "https://mirgenedb.org/download",
                    "terms_or_citation_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6943042/",
                    "licence_scope": (
                        "CC0 per the MirGeneDB publication; "
                        "not a MiRAGE output naming source"
                    ),
                }
            )
        write_csv(
            result_dir / "data_attribution.csv",
            [
                "provider",
                "dataset",
                "role",
                "source_url",
                "terms_or_citation_url",
                "licence_scope",
            ],
            attribution_rows,
        )

        write_analysis_state(
            results_root,
            job_id,
            {
                "jobId": job_id,
                "toolName": TOOL_NAME,
                "createdAt": utc_now(),
                "tissue": tissue_code,
                "condition": condition,
                "inputType": input_type,
                "inputFormat": input_parse.input_format,
                "inputSource": input_parse.source_label,
                "mirnaNamingScheme": MIRNA_NAMING_SCHEME,
                "matchingMode": matching_mode,
                "profileId": int(profile["profile_id"]),
                "profileSource": profile["source_name"],
                "maxMirnaMolecules": max_mirna_molecules,
                "maxMrnaMolecules": max_mrna_molecules,
                "activeMirnaFraction": active_mirna_fraction,
                "randomSeed": seed,
                "mirnaWeights": mirna_weights,
                "matchedDeltaRNAome": expression_map(expression_rows, "matched_state_tpm"),
                "deltaData1": expression_map(delta_data_1_rows, "deltaData1_tpm"),
                "deltaRNAome": expression_map(delta_data_1_rows, "deltaData1_tpm"),
                "rawInputRetained": False,
            },
        )

        conn.execute(
            """
            INSERT INTO analysis_job (
              job_id, tissue_code, condition, input_type, status, warning_count,
              matched_pairs, completed_at, result_dir
            )
            VALUES (?, ?, ?, ?, 'completed', ?, ?, ?, ?)
            """,
            (
                job_id,
                tissue_code,
                condition,
                input_type,
                len(warnings),
                len(match_rows),
                utc_now(),
                str(result_dir),
            ),
        )
        conn.commit()

        top_matched_rows = sorted(
            [row for row in expression_rows if int(row["matched_molecules"]) > 0],
            key=lambda row: (-int(row["matched_molecules"]), -float(row["matched_fraction"]), row["Gene_Symbol"]),
        )[:25]
        top_matched = [
            {
                "Gene_Symbol": row["Gene_Symbol"],
                "matched_state_tpm": round(float(row["matched_state_tpm"]), 8),
                "matched_molecules": int(row["matched_molecules"]),
                "virtual_count": int(row["virtual_count"]),
                "matched_fraction": round(float(row["matched_fraction"]), 8),
            }
            for row in top_matched_rows
        ]

        files = {
            name: f"/api/results/{job_id}/{name}"
            for name in [
                "corrected_expression.csv",
                "delta_data_1.csv",
                "match_pairs.csv",
                "normalized_mirna.csv",
                "matching_diagnostics.csv",
                "data_attribution.csv",
            ]
        }
        return {
            "jobId": job_id,
            "toolName": TOOL_NAME,
            "status": "completed",
            "createdAt": utc_now(),
            "tissue": tissue_code,
            "condition": condition,
            "profileSource": profile["source_name"],
            "inputType": input_type,
            "inputFormat": input_parse.input_format,
            "mirnaNamingScheme": MIRNA_NAMING_SCHEME,
            "randomSeed": seed,
            "summary": {
                "inputMirnas": len(mirna_weights),
                "matchingMode": matching_mode,
                "mirnaVirtualMolecules": sum(mirna_counts.values()),
                "activeMirnaFraction": active_mirna_fraction,
                "activeMirnaMolecules": len(active_stream),
                "referenceGenes": len(mrna_profile),
                "mrnaVirtualMolecules": max_mrna_molecules,
                "matchedPairs": len(match_rows),
                "genesWithMatches": sum(1 for state in mrna_profile.values() if int(state["matched"]) > 0),
                "deltaData1Genes": len(delta_data_1_rows),
                "deltaData1MaxAbsTpmDifference": round(restoration_summary["deltaData1MaxAbsTpmDifference"], 12),
                "deltaData1MeanAbsTpmDifference": round(restoration_summary["deltaData1MeanAbsTpmDifference"], 12),
                "originalTpmTotal": round(expression_summary["originalTpmTotal"], 8),
                "originalVirtualMrnaMolecules": int(expression_summary["originalVirtualMrnaMolecules"]),
                "correctedVirtualMrnaMolecules": round(expression_summary["matchedVirtualMrnaMolecules"], 8),
                "matchingDiagnostics": matching_diagnostics,
                "warnings": len(warnings),
                "rawInputRetained": False,
            },
            "files": files,
            "warnings": warnings[:50],
            "topMatchedGenes": top_matched,
        }
    finally:
        conn.close()


def run_option_mirna_amplification(db_path: Path, payload: dict[str, Any], results_root: Path) -> dict[str, Any]:
    job_id = str(payload.get("jobId") or "").strip()
    effect = str(payload.get("effect") or "").strip()
    raw_mirna = str(payload.get("mirna") or "").strip()
    if effect not in {"weak", "strong"}:
        raise ValueError("effect must be 'weak' or 'strong'.")
    if not job_id or not raw_mirna:
        raise ValueError("jobId and mirna are required.")

    state = load_analysis_state(results_root, job_id)
    require_current_mirna_naming(state)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        canonical = canonical_from_payload(conn, raw_mirna)
        base_weights = {str(k): float(v) for k, v in state["mirnaWeights"].items()}
        baseline = base_weights.get(canonical, 0.0)
        if baseline <= 0:
            baseline = min_positive_expression(base_weights)
        multiplier = 100 if effect == "weak" else 1000
        variant_weights = dict(base_weights)
        variant_weights[canonical] = baseline * multiplier

        delta_data_1 = state.get("deltaData1") or state.get("deltaRNAome")
        if not isinstance(delta_data_1, dict) or not delta_data_1:
            raise ValueError("deltaData#1 was not found. Run the basic analysis again.")
        simulation = simulate_expression_profile(
            conn,
            profile_id=int(state["profileId"]),
            input_type=str(state["inputType"]),
            mirna_weights=variant_weights,
            matching_mode=str(state["matchingMode"]),
            max_mirna_molecules=int(state["maxMirnaMolecules"]),
            max_mrna_molecules=int(state["maxMrnaMolecules"]),
            active_mirna_fraction=parse_fraction(state.get("activeMirnaFraction"), 0.5),
            seed=stable_seed(job_id, "option_mirna_amplification", canonical, effect),
            baseline_tpm={str(k): float(v) for k, v in delta_data_1.items()},
        )
    finally:
        conn.close()

    reference = {str(k): float(v) for k, v in delta_data_1.items()}
    variant = simulation["delta_rnaome"]
    change_rows = compare_expression_profiles(
        reference,
        variant,
        f"{canonical}_{effect}_deltaData2_vs_deltaData1",
    )
    filename = f"option_mirna_amplification_{safe_slug(canonical)}_{effect}.csv"
    write_csv(
        results_root / job_id / filename,
        [
            "comparison",
            "threshold",
            "Gene_Symbol",
            "reference_tpm",
            "variant_tpm",
            "direction",
            "fold_change",
        ],
        change_rows,
    )
    top_changes = sorted(
        change_rows,
        key=lambda row: (-float(row["threshold"]), -float(row["fold_change"]) if row["fold_change"] != "inf" else -math.inf, row["Gene_Symbol"]),
    )[:25]
    return {
        "jobId": job_id,
        "status": "completed",
        "option": "mirna_amplification",
        "mirna": canonical,
        "effect": effect,
        "multiplier": multiplier,
        "file": f"/api/results/{job_id}/{filename}",
        "summary": {
            "changed1_5x": sum(1 for row in change_rows if float(row["threshold"]) == 1.5),
            "changed2x": sum(1 for row in change_rows if float(row["threshold"]) == 2.0),
            "matchedPairs": simulation["summary"]["matchedPairs"],
            "correctedVirtualMrnaMolecules": simulation["summary"]["correctedVirtualMrnaMolecules"],
        },
        "warnings": simulation["warnings"],
        "topChanges": top_changes,
    }


def percentage_value(value: Any, label: str) -> int:
    parsed = int(value)
    allowed = {0, 10, 20, 30, 40, 50}
    if parsed not in allowed:
        raise ValueError(f"{label} must be one of 0, 10, 20, 30, 40, 50.")
    return parsed


def isomir_weights(
    base_weights: dict[str, float],
    original: str,
    isomir_a: str,
    isomir_b: str,
    percent_a: int,
    percent_b: int,
    scenario: str,
) -> dict[str, float]:
    source_total = base_weights.get(original, 0.0)
    if source_total <= 0:
        source_total = min_positive_expression(base_weights)
    original_percent = 100 - percent_a - percent_b
    weights = dict(base_weights)
    weights[original] = source_total * original_percent / 100
    weights[isomir_a] = source_total * percent_a / 100
    weights[isomir_b] = source_total * percent_b / 100
    if scenario == "no_original":
        weights[original] = 0.0
    elif scenario == "no_isomir":
        weights[isomir_a] = 0.0
        weights[isomir_b] = 0.0
    elif scenario != "coexist":
        raise ValueError(f"Unknown isomiR scenario: {scenario}")
    return weights


def run_option_isomir(db_path: Path, payload: dict[str, Any], results_root: Path) -> dict[str, Any]:
    job_id = str(payload.get("jobId") or "").strip()
    raw_original = str(payload.get("originalMirna") or "").strip()
    raw_isomir_a = str(payload.get("isomirA") or "").strip()
    raw_isomir_b = str(payload.get("isomirB") or "").strip()
    if not all([job_id, raw_original, raw_isomir_a, raw_isomir_b]):
        raise ValueError("jobId, originalMirna, isomirA, and isomirB are required.")
    percent_a = percentage_value(payload.get("isomirAPercent", 10), "isomirAPercent")
    percent_b = percentage_value(payload.get("isomirBPercent", 10), "isomirBPercent")
    if percent_a + percent_b > 100:
        raise ValueError("The combined 5' isomiR percentage cannot exceed 100%.")

    state = load_analysis_state(results_root, job_id)
    require_current_mirna_naming(state)
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    try:
        original = canonical_from_payload(conn, raw_original)
        isomir_a = canonical_from_payload(conn, raw_isomir_a)
        isomir_b = canonical_from_payload(conn, raw_isomir_b)
        if len({original, isomir_a, isomir_b}) != 3:
            raise ValueError("originalMirna, isomirA, and isomirB must be distinct.")
        for item in [isomir_a, isomir_b]:
            if not is_targetscan_registered(conn, item):
                raise ValueError(f"5' isomiR has no TargetScan default predictions: {item}")

        base_weights = {str(k): float(v) for k, v in state["mirnaWeights"].items()}
        simulations: dict[str, dict[str, Any]] = {}
        for scenario in ["coexist", "no_original", "no_isomir"]:
            weights = isomir_weights(
                base_weights,
                original,
                isomir_a,
                isomir_b,
                percent_a,
                percent_b,
                scenario,
            )
            simulations[scenario] = simulate_expression_profile(
                conn,
                profile_id=int(state["profileId"]),
                input_type=str(state["inputType"]),
                mirna_weights=weights,
                matching_mode=str(state["matchingMode"]),
                max_mirna_molecules=int(state["maxMirnaMolecules"]),
                max_mrna_molecules=int(state["maxMrnaMolecules"]),
                active_mirna_fraction=parse_fraction(state.get("activeMirnaFraction"), 0.5),
                seed=stable_seed(job_id, "option_isomir", original, isomir_a, isomir_b, scenario, percent_a, percent_b),
            )
    finally:
        conn.close()

    coexist = simulations["coexist"]["delta_rnaome"]
    change_rows = []
    change_rows.extend(
        compare_expression_profiles(
            coexist,
            simulations["no_original"]["delta_rnaome"],
            "no_original_miRNA_vs_coexist",
        )
    )
    change_rows.extend(
        compare_expression_profiles(
            coexist,
            simulations["no_isomir"]["delta_rnaome"],
            "no_5p_isomiR_vs_coexist",
        )
    )
    for row in change_rows:
        row["original_miRNA"] = original
        row["isomir_a"] = isomir_a
        row["isomir_a_percent"] = percent_a
        row["isomir_b"] = isomir_b
        row["isomir_b_percent"] = percent_b

    filename = (
        f"option_5p_isomir_{safe_slug(original)}_"
        f"{safe_slug(isomir_a)}_{percent_a}_{safe_slug(isomir_b)}_{percent_b}.csv"
    )
    write_csv(
        results_root / job_id / filename,
        [
            "comparison",
            "threshold",
            "Gene_Symbol",
            "reference_tpm",
            "variant_tpm",
            "direction",
            "fold_change",
            "original_miRNA",
            "isomir_a",
            "isomir_a_percent",
            "isomir_b",
            "isomir_b_percent",
        ],
        change_rows,
    )
    counts: dict[str, int] = {}
    for row in change_rows:
        key = f"{row['comparison']}_{row['threshold']}x"
        counts[key] = counts.get(key, 0) + 1
    top_changes = sorted(
        change_rows,
        key=lambda row: (-float(row["threshold"]), -float(row["fold_change"]) if row["fold_change"] != "inf" else -math.inf, row["Gene_Symbol"]),
    )[:25]
    warnings: list[str] = []
    for scenario in ["coexist", "no_original", "no_isomir"]:
        warnings.extend(f"{scenario}: {warning}" for warning in simulations[scenario]["warnings"])
    return {
        "jobId": job_id,
        "status": "completed",
        "option": "isomir",
        "originalMirna": original,
        "isomirA": isomir_a,
        "isomirAPercent": percent_a,
        "isomirB": isomir_b,
        "isomirBPercent": percent_b,
        "file": f"/api/results/{job_id}/{filename}",
        "summary": {
            "totalRows": len(change_rows),
            "counts": counts,
            "coexistMatchedPairs": simulations["coexist"]["summary"]["matchedPairs"],
            "noOriginalMatchedPairs": simulations["no_original"]["summary"]["matchedPairs"],
            "noIsomirMatchedPairs": simulations["no_isomir"]["summary"]["matchedPairs"],
        },
        "warnings": warnings,
        "topChanges": top_changes,
    }
